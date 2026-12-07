// Exact sensitive geometry enumeration, including global budgets and tie order.
#include <map>
#include <queue>
#include <tuple>
struct Hit {i64 q,t;u64 key;bool operator<(const Hit &o)const{return std::tie(q,t,key)<std::tie(o.q,o.t,o.key);}bool operator==(const Hit&o)const{return q==o.q&&t==o.t&&key==o.key;}};
using Group=std::array<i64,5>;
struct GroupHash {
    size_t operator()(const Group &g)const noexcept {
        // Only affects the lookup table; traversal is explicitly sorted below.
        u64 h=1469598103934665603ULL;
        for(i64 x:g){u64 v=u64(x);v^=v>>30;v*=0xbf58476d1ce4e5b9ULL;v^=v>>27;
            v*=0x94d049bb133111ebULL;v^=v>>31;h=(h^v)*1099511628211ULL;}
        return size_t(h);
    }
};
using Identity=std::array<i64,12>;
using Priority=std::array<i64,12>;
struct Proposal {i64 a,b,qf,tf,diag,qs,qe,ts,te;Hit left,right;u64 serial;};
struct Geometry {std::vector<Proposal> proposals;i64 counts[8]={};};
static i64 floor_div(i64 x,i64 y){i64 q=x/y,r=x%y;return q-(r<0);}
static Geometry *make_geometry(PairIndex &index,i64 qlen,i64 tlen,bool indexed_query,int mode,
    i64 maxocc,i64 maxhits,i64 maxchecks,i64 maxcorridors,i64 distance,i64 band) {
    auto result=new Geometry();
    try {
        // excluded frequency, hits, excluded hit budget, checks, unvisited
        // groups, raw corridors, duplicate corridors, corridor cap exclusions.
        auto &counts=result->counts;
        std::unordered_map<Group,std::vector<Hit>,GroupHash> groups;
        for(const auto &r:index.rows) {
            __uint128_t product=__uint128_t(r.own_count)*r.other_count;
            require(product<=u64(std::numeric_limits<i64>::max()),"hit product overflow");i64 total=i64(product);
            if(std::max(r.own_count,r.other_count)>u64(maxocc)){counts[0]+=total;continue;}
            i64 available=std::min(total,maxhits-counts[1]);counts[2]+=total-available;
            for(i64 n=0;n<available;++n) {
                u64 pair=available>1?u64(__uint128_t(n)*u64(total-1)/u64(available-1)):0;
                const Occ &own=index.position(r.own_offset+pair/r.other_count),&other=index.position(r.other_offset+pair%r.other_count);
                const Occ &q=indexed_query?own:other,&t=indexed_query?other:own;
                i64 qs=q.strand?qlen-q.end:q.start,ts=t.strand?tlen-t.end:t.start;
                Group g={q.strand,t.strand,q.frame,t.frame,mode?0:qs-ts};
                groups[g].push_back({qs,ts,r.key});++counts[1];
            }
        }
        std::map<Identity,Proposal> proposals;
        using HeapItem=std::pair<Priority,Identity>;
        std::priority_queue<HeapItem,std::vector<HeapItem>,std::greater<HeapItem>> retained;
        u64 serial=0;i64 gi=0,width=3*band+1;
        using GroupEntry=decltype(groups)::value_type;
        std::vector<GroupEntry*> ordered_groups;ordered_groups.reserve(groups.size());
        for(auto &entry:groups)ordered_groups.push_back(&entry);
        std::sort(ordered_groups.begin(),ordered_groups.end(),[](const GroupEntry *a,const GroupEntry *b){return a->first<b->first;});
        for(auto *group_and_hits:ordered_groups) {
            const auto &g=group_and_hits->first;auto &hits=group_and_hits->second;
            std::sort(hits.begin(),hits.end());hits.erase(std::unique(hits.begin(),hits.end()),hits.end());
            std::map<i64,std::vector<Hit>> buckets;
            if(mode==2)for(const auto&h:hits)buckets[floor_div(h.q-h.t,width)].push_back(h);
            for(i64 right_index=0;right_index<i64(hits.size());++right_index) {
                const Hit &right=hits[right_index];i64 plain=right_index-1;
                struct Cursor{const std::vector<Hit>*items=nullptr;i64 low=0,pos=-1;};
                Cursor cursors[3];
                if(mode==2) {
                    i64 bucket=floor_div(right.q-right.t,width);
                    for(int i=0;i<3;++i) {
                        auto it=buckets.find(bucket+i-1);if(it==buckets.end())continue;
                        const auto &v=it->second;
                        i64 lo=std::lower_bound(v.begin(),v.end(),right.q-3*distance,[](const Hit&h,i64 x){return h.q<x;})-v.begin();
                        i64 hi=std::upper_bound(v.begin(),v.end(),right.q-21,[](i64 x,const Hit&h){return x<h.q;})-v.begin();
                        cursors[i]={&v,lo,hi-1};
                    }
                }
                while(true) {
                    const Hit *lp=nullptr;
                    if(mode==2) {
                        int best=-1;
                        for(int i=0;i<3;++i)if(cursors[i].items&&cursors[i].pos>=cursors[i].low) {
                            const Hit &h=(*cursors[i].items)[cursors[i].pos];
                            if(best<0||(*cursors[best].items)[cursors[best].pos]<h)best=i;
                        }
                        if(best<0)break;
                        lp=&(*cursors[best].items)[cursors[best].pos--];
                    } else {if(plain<0)break;lp=&hits[plain--];}
                    const Hit &left=*lp;i64 d=right.q-left.q;
                    if(d>3*distance)break;
                    if(counts[3]>=maxchecks)break;
                    ++counts[3];
                    if(d<21||right.t-left.t<21)continue;
                    i64 td=right.t-left.t;
                    if(mode&&(td>3*distance||d==td||std::abs(d-td)>3*band))continue;
                    constexpr u64 keymask=(u64(1)<<20)-1;
                    if((left.key&keymask)==(right.key&keymask))continue;
                    Identity id{};std::copy(g.begin(),g.begin()+4,id.begin());
                    if(mode){id[4]=left.q;id[5]=right.q;id[6]=left.t;id[7]=right.t;
                        id[8]=left.key>>20;id[9]=left.key&keymask;id[10]=right.key>>20;id[11]=right.key&keymask;}
                    else{id[4]=g[4];id[5]=left.q;id[6]=right.q+21;}
                    ++counts[5];
                    if(proposals.find(id)!=proposals.end())++counts[6];
                    else if(mode==1&&i64(proposals.size())>=maxcorridors)++counts[7];
                    else {
                        i64 diag=mode?left.q-left.t:g[4];
                        proposals.emplace(id,Proposal{g[0],g[1],g[2],g[3],diag,left.q,right.q+21,left.t,right.t+21,left,right,serial++});
                        if(mode==2) {
                            Priority priority={right.q-left.q,-g[0],-g[1],-g[2],-g[3],-diag,-left.q,-left.t,
                                -i64(left.key>>20),-i64(right.key>>20),-i64(left.key&keymask),-i64(right.key&keymask)};
                            retained.push({priority,id});
                            if(i64(retained.size())>maxcorridors){proposals.erase(retained.top().second);retained.pop();++counts[7];}
                        }
                    }
                    // The nearest admissible disjoint witness ends this visit,
                    // including duplicates and excluded corridors.
                    break;
                }
                if(counts[3]>=maxchecks)break;
            }
            if(counts[3]>=maxchecks){counts[4]=i64(groups.size())-gi-1;break;}
            ++gi;
        }
        for(auto&kv:proposals)result->proposals.push_back(kv.second);
        std::sort(result->proposals.begin(),result->proposals.end(),[](const Proposal &x,const Proposal &y){
            return std::make_tuple(-(x.qe-x.qs),x.a,x.b,x.qf,x.tf,x.diag,x.qs,x.serial)<
                   std::make_tuple(-(y.qe-y.qs),y.a,y.b,y.qf,y.tf,y.diag,y.qs,y.serial);
        });
        if(i64(result->proposals.size())>maxcorridors){counts[7]+=i64(result->proposals.size())-maxcorridors;result->proposals.resize(size_t(maxcorridors));}
    }catch(...){delete result;throw;}
    return result;
}
extern "C" {
void *lia_geometry(void*p,i64 qlen,i64 tlen,int indexed_query,int mode,i64 maxocc,i64 maxhits,i64 maxchecks,i64 maxcorridors,i64 distance,i64 band){try{
    require(p&&maxocc>0&&maxhits>0&&maxchecks>0&&maxcorridors>0&&distance>0&&band>0,"geometry arguments");
    return make_geometry(*static_cast<PairIndex*>(p),qlen,tlen,indexed_query,mode,maxocc,maxhits,maxchecks,maxcorridors,distance,band);
}CATCH_RETURN(nullptr)}
i64 lia_geometry_view(void*p,const Proposal**out,i64*counts){auto&r=*static_cast<Geometry*>(p);*out=r.proposals.data();std::copy(r.counts,r.counts+8,counts);return r.proposals.size();}
void lia_geometry_free(void*p){delete static_cast<Geometry*>(p);}
}
