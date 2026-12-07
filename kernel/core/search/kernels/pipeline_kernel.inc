#include <set>
#include <cmath>
// Reuse the existing regional alignment implementation verbatim. Its production
// file and original .so are unchanged; integer scores and traceback are identical.
#include <engine/region_kernel.hpp>
struct Pair {i64 q,t,strand;bool operator<(const Pair&o)const{return std::tie(q,t,strand)<std::tie(o.q,o.t,o.strand);}bool operator==(const Pair&o)const{return q==o.q&&t==o.t&&strand==o.strand;}};
template<class Range> static std::vector<RankRun> compress_pairs(const Range&pairs) {
    std::vector<RankRun> result;
    for(auto p:pairs) {
        i64 strand=p.strand==0?1:-1;
        if(!result.empty()) {auto&r=result.back();if(r.strand==strand&&r.qe==p.q&&(strand==1?r.te==p.t:r.ts==p.t+1)){
            r.qe=p.q+1;r.ts=std::min(r.ts,p.t);r.te=std::max(r.te,p.t+1);continue;}}
        result.push_back({p.q,p.q+1,p.t,p.t+1,strand});
    }
    return result;
}
struct LocalAudit {i64 a,b,c,d,strand,old_score,new_score,added,removed;};
struct LocalResult {std::vector<RankRun> paths;std::vector<LocalAudit> audit;i64 counts[5]={};};
static i64 pair_difference(const std::set<Pair>&a,const std::set<Pair>&b) {i64 count=0;for(auto p:a)count+=b.find(p)==b.end();return count;}
#include <kernels/chain_penalty.inc>

template<class Penalty> static int chain_predecessors(const i64*q,const i64*axis,const double*weights,
        i64 n,i64 k,i64 predecessors,i64 maxgap,double*scores,i64*parents,i64*lengths,Penalty& penalty_for){
for(i64 i=0;i<n;++i){scores[i]=double(k)*weights[i];parents[i]=-1;lengths[i]=1;}
    for(i64 i=0;i<n;++i)for(i64 j=i-1;j>=std::max(i64(0),i-predecessors);--j){
        i64 dq=q[i]-q[j];if(dq<=0)continue;if(dq>maxgap)break;i64 dt=axis[i]-axis[j];if(dt<=0||dt>maxgap)continue;
        i64 imbalance=std::abs(dq-dt),extent=std::max(dq,dt);
        double penalty=penalty_for(imbalance,extent);
        double candidate=scores[j]+double(k)*weights[i]-penalty;i64 length=lengths[j]+1;
        if(std::make_tuple(candidate,length,-j)>std::make_tuple(scores[i],lengths[i],-parents[i])){scores[i]=candidate;parents[i]=j;lengths[i]=length;}
    }return 0;
}

extern "C" {
void *lia_compress(const Pair*input,i64 n){try{require(n>=0,"pair count");std::set<Pair> pairs(input,input+n);auto*out=new RankResult();try{out->paths=compress_pairs(pairs);}catch(...){delete out;throw;}return out;}CATCH_RETURN(nullptr)}
void *lia_local_exchange(const char*q,i64 nq,const char*t,i64 nt,const RankRun*paths,i64 np,const RankRun*paired,i64 nr) {try{
    require(nq>=0&&nt>=0&&np>=0&&nr>=0,"local exchange arguments");auto*out=new LocalResult();
    try {
        std::set<Pair> selected;
        for(i64 i=0;i<nr;++i){const auto&p=paired[i];for(i64 x=p.qs;x<p.qe;++x)selected.insert({x,p.strand==1?p.ts+x-p.qs:p.te-1-x+p.qs,p.strand==1?0:1});}
        // Keep a target-ordered view of the same pairs. Each local window needs
        // the union of query-overlapping and target-overlapping pairs; scanning
        // the whole selected set for every proposal dominated large cases.
        std::set<std::tuple<i64,i64,i64>> by_target;
        for(const auto& p:selected)by_target.emplace(p.t,p.q,p.strand);
        const auto initial=selected;using Window=std::array<i64,5>;std::vector<Window> proposals;
        for(i64 strand:{1,-1}) {
            std::vector<RankRun> ps;for(i64 i=0;i<np;++i)if(paths[i].strand==strand)ps.push_back(paths[i]);
            std::stable_sort(ps.begin(),ps.end(),[](const RankRun&a,const RankRun&b){return a.qs<b.qs;});
            for(size_t i=1;i<ps.size();++i){auto left=ps[i-1],right=ps[i];i64 lb=strand==1?left.te:nt-left.ts,ra=strand==1?right.ts:nt-right.te;
                i64 dq=right.qs-left.qe,dt=ra-lb;if(std::min(dq,dt)<0||std::max(dq,dt)>256||dq+dt==0)continue;
                i64 flank=std::min({i64(64),left.qe-left.qs,right.qe-right.qs});if(flank<16)continue;
                proposals.push_back({left.qe-flank,right.qs+flank,lb-flank,ra+flank,strand==1?0:1});}
        }
        out->counts[0]=proposals.size();std::sort(proposals.begin(),proposals.end());proposals.erase(std::unique(proposals.begin(),proposals.end()),proposals.end());
        std::sort(proposals.begin(),proposals.end(),[](const Window&a,const Window&b){return a[1]-a[0]!=b[1]-b[0]?a[1]-a[0]<b[1]-b[0]:a<b;});
        std::string reverse(size_t(nt),0);for(i64 i=0;i<nt;++i){char c=t[nt-1-i];reverse[i]=base(c)<0?c:complement(c);}
        std::vector<std::pair<i64,i64>> used;
        for(auto w:proposals) {
            auto a=w[0],b=w[1],c=w[2],d=w[3],strand=w[4];i64 area=(b-a)*(d-c);
            if(out->counts[1]+area>64000000)continue;
            bool skip=false;for(auto [x,z]:used)if(a<z&&x<b){skip=true;break;}if(skip)continue;
            require(0<=a&&a<b&&b<=nq&&0<=c&&c<d&&d<=nt,"local window bounds");
            const char*target=strand==0?t:reverse.data();std::set<Pair> inside;
            for(auto it=selected.lower_bound({a,std::numeric_limits<i64>::min(),std::numeric_limits<i64>::min()});it!=selected.end()&&it->q<b;++it)inside.insert(*it);
            const i64 target_lo=strand==0?c:nt-d,target_hi=strand==0?d:nt-c;
            for(auto it=by_target.lower_bound({target_lo,std::numeric_limits<i64>::min(),std::numeric_limits<i64>::min()});it!=by_target.end()&&std::get<0>(*it)<target_hi;++it)inside.insert({std::get<1>(*it),std::get<0>(*it),std::get<2>(*it)});
            std::set<std::pair<i64,i64>> old;
            for(auto p:inside){i64 y=strand==0?p.t:nt-1-p.t;if(p.strand!=strand||!(a<=p.q&&p.q<b&&c<=y&&y<d)){skip=true;break;}old.insert({p.q-a,y-c});}
            if(skip)continue;
            i64 prior=0;std::pair<i64,i64> previous;bool first=true;
            for(auto [x,y]:old) {
                char u=q[a+x],v=target[c+y];int ub=base(u),vb=base(v);bool transition=(u=='A'&&v=='G')||(u=='G'&&v=='A')||(u=='C'&&v=='T')||(u=='T'&&v=='C');
                prior+=ub<0||vb<0?-1000000:u==v?2:transition?-1:-2;
                if(!first){i64 dq=x-previous.first-1,dt=y-previous.second-1;if(std::min(dq,dt)<0){skip=true;break;}if(dq)prior-=4+dq-1;if(dt)prior-=4+dt-1;}
                first=false;previous={x,y};
            }
            if(skip)continue;
            std::vector<char> ops(size_t(b-a+d-c+1),0);int ends[5];int count=region_sw(q+a,int(b-a),target+c,int(d-c),1,ends,ops.data(),int(ops.size()));
            require(count>=0,"regional local kernel failure");out->counts[1]+=area;
            if(ends[0]!=0||ends[2]!=0||ends[1]!=b-a||ends[3]!=d-c)continue;
            std::set<std::pair<i64,i64>> fresh;i64 x=0,y=0;
            for(int i=0;i<count;++i){char op=ops[i];if(op=='='||op=='X')fresh.insert({x,y});x+=op!='D';y+=op!='I';}
            for(int i=0;i<8;++i)for(auto p:{std::pair<i64,i64>{i,i},{b-a-1-i,d-c-1-i}})if(old.find(p)==old.end()||fresh.find(p)==fresh.end())skip=true;
            if(skip||ends[4]<prior+2||fresh.size()<old.size())continue;
            std::set<Pair> absolute;for(auto [x,y]:fresh)absolute.insert({a+x,strand==0?c+y:nt-1-c-y,strand});
            i64 added=pair_difference(absolute,inside),removed=pair_difference(inside,absolute);
            for(auto p:inside){selected.erase(p);by_target.erase({p.t,p.q,p.strand});}
            for(auto p:absolute){selected.insert(p);by_target.emplace(p.t,p.q,p.strand);}used.push_back({a,b});
            out->audit.push_back({a,b,c,d,strand,prior,ends[4],added,removed});
        }
        out->paths=compress_pairs(selected);out->counts[2]=out->audit.size();out->counts[3]=pair_difference(selected,initial);out->counts[4]=pair_difference(initial,selected);
    }catch(...){delete out;throw;}
    return out;
}CATCH_RETURN(nullptr)}
i64 lia_local_view(void*p,const RankRun**paths,const LocalAudit**audit,i64*na,i64*counts){auto&r=*static_cast<LocalResult*>(p);*paths=r.paths.data();*audit=r.audit.data();*na=r.audit.size();std::copy(r.counts,r.counts+5,counts);return r.paths.size();}
void lia_local_free(void*p){delete static_cast<LocalResult*>(p);}
int lia_chain(const i64*q,const i64*axis,const double*weights,i64 n,i64 k,i64 predecessors,i64 maxgap,double*scores,i64*parents,i64*lengths){try{
    require(n>=0&&predecessors>=0,"chain sizes");
    if(n>=512&&predecessors>=8&&std::getenv("LIA_NO_DNA_CHAIN_PENALTY")==nullptr){
        ChainPenalty penalty;
        return chain_predecessors(q,axis,weights,n,k,predecessors,maxgap,scores,parents,lengths,penalty);
    }
    auto direct=[](i64 imbalance,i64 extent){
        return 0.35+0.30*std::log1p(double(imbalance))+0.035*std::sqrt(double(extent));
    };
    return chain_predecessors(q,axis,weights,n,k,predecessors,maxgap,scores,parents,lengths,direct);
}CATCH_RETURN(-1)}
i64 lia_bridge(const char*q,i64 m,const char*t,i64 n,char*ops,i64 capacity,i64*score){try{
    require(m>=0&&n>=0&&m+n+2<=capacity,"bridge dimensions");constexpr i64 neg=-1000000000000;
    require(u64(m+1)<=std::numeric_limits<size_t>::max()/u64(n+1)/3/sizeof(i64),"bridge allocation overflow");
    std::vector<std::array<i64,3>> values(size_t((m+1)*(n+1)),{neg,neg,neg});values[0]={0,neg,neg};
    std::vector<std::array<uint8_t,3>> trace(values.size(),{0,0,0});
    for(i64 i=0;i<=m;++i)for(i64 j=0;j<=n;++j){if(i==0&&j==0)continue;size_t cell=size_t(i*(n+1)+j);
        for(int state=0;state<3;++state){i64 di=state!=2,dj=state!=1;if(i<di||j<dj)continue;
            auto previous=values[size_t((i-di)*(n+1)+j-dj)];i64 best=neg;int parent=0;
            for(int s=0;s<3;++s){i64 v=previous[s]+(state==0?(q[i-1]==t[j-1]?3:-2):-(s==state?1:4));
                if(s==0||v>best){best=v;parent=s;}}
            values[cell][state]=best;trace[cell][state]=uint8_t(parent);
        }
    }
    int state=0;auto v=values.back();for(int s=1;s<3;++s)if(v[s]>v[state])state=s;*score=v[state];
    i64 i=m,j=n,written=0;ops[written++]='M';
    while(i||j){int prior=trace[size_t(i*(n+1)+j)][state];ops[written++]="MID"[state];i-=state!=2;j-=state!=1;state=prior;}
    ops[written++]='M';std::reverse(ops,ops+written);return written;
}CATCH_RETURN(-1)}
}
