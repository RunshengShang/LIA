// Whole DNA seed dataflow: conservative sketch, window winners, capped hits.
#include <cstdlib>
#include <deque>
#include <memory>

static u64 dna_rank(u64 v) {
    v+=0x9E3779B97F4A7C15ULL;
    v=(v^(v>>30))*0xBF58476D1CE4E5B9ULL;
    v=(v^(v>>27))*0x94D049BB133111EBULL;
    return v^(v>>31);
}
template<class Cell> struct DNAsketch {
    std::vector<Cell> tables[3];u64 mask;Cell saturation;
    DNAsketch(int bits,u64 cap):mask((u64(1)<<bits)-1),saturation(Cell(cap)) {
        for(auto &t:tables)t.resize(size_t(mask+1));
    }
    std::array<u64,3> indices(u64 key) const {
        return {dna_rank(key^0x243F6A8885A308D3ULL)&mask,
                dna_rank(key^0x13198A2E03707344ULL)&mask,
                dna_rank(key^0xA4093822299F31D0ULL)&mask};
    }
    void add(u64 key) {
        auto ix=indices(key);Cell minimum=std::min({tables[0][ix[0]],tables[1][ix[1]],tables[2][ix[2]]});
        Cell updated=Cell(std::min(u64(saturation),u64(minimum)+1));
        for(int i=0;i<3;++i)if(tables[i][ix[i]]==minimum)tables[i][ix[i]]=updated;
    }
    u64 get(u64 key) const {auto ix=indices(key);return std::min({tables[0][ix[0]],tables[1][ix[1]],tables[2][ix[2]]});}
};
using DNASeeds=std::vector<DNARecord>;
using DNAMap=std::unordered_map<u64,DNASeeds>;
struct DNAAnchor {i64 q,t,strand;double weight;u64 key;i64 span;};
struct DNAVote {u64 key;i64 q,t,strand;};
struct DNASpan {i64 start,end;};
struct DNAResult {
    std::vector<DNAAnchor> anchors;std::vector<DNAVote> votes;
    std::vector<DNASpan> repeats[2];i64 stats[4]={};
};

template<class Cell> static void dna_minimizers(const char*s,i64 n,int k,i64 window,
        const double*terms,const DNAsketch<Cell>&sketch,DNAMap &out,i64&selected,
        const DNAMap* partner=nullptr) {
    using Rank=std::tuple<u64,double,u64,i64>;
    struct Item {i64 index;Rank rank;DNARecord seed;};
    std::deque<Item> candidates;i64 count=0,previous=-2,last=-1;
    auto emit=[&](){const auto &seed=candidates.front().seed;
        if(seed.pos!=last){
            if(!partner||partner->find(seed.key)!=partner->end()) out[seed.key].push_back(seed);
            last=seed.pos;
            ++selected;
        }
    };
    auto flush=[&](){if(count>0&&count<window&&!candidates.empty())emit();};
    DNAState stream(s,n,k,false,terms);DNARecord seed;
    while(stream.next(seed)) {
        if(seed.pos!=previous+1){flush();candidates.clear();count=0;}
        Rank rank={sketch.get(seed.key),-seed.entropy,dna_rank(seed.key),seed.pos};
        while(!candidates.empty()&&candidates.back().rank>rank)candidates.pop_back();
        candidates.push_back({count,rank,seed});i64 first=count-window+1;
        while(!candidates.empty()&&candidates.front().index<first)candidates.pop_front();
        if(first>=0)emit();
        ++count;previous=seed.pos;
    }
    flush();
}
// The joint sketch reads canonical keys only. Keep its original query-then-
// target update order, canonical tie, and resets, without computing entropy or
// storing orientation. Every valid full window still increments the audit count.
template<class Cell> static void dna_add_sketch(const char* sequence,i64 length,int k,
        DNAsketch<Cell>& sketch,i64& total) {
    const u64 mask=k==32?~u64(0):(u64(1)<<(2*k))-1;
    const int shift=2*(k-1);
    u64 forward=0,reverse=0;
    int valid=0;
    for(i64 position=0;position<length;++position){
        const int c=base(sequence[position]);
        if(c<0){forward=reverse=0;valid=0;continue;}
        forward=((forward<<2)|c)&mask;
        reverse=(reverse>>2)|(u64(3-c)<<shift);
        if(valid<k) ++valid;
        if(valid<k) continue;
        sketch.add(std::min(forward,reverse));
        ++total;
    }
}

template<class Cell> static void dna_normal_maps(const char*q,i64 n,const char*t,i64 m,int k,
        i64 window,int bits,u64 cap,const double*terms,DNAMap&qm,DNAMap&tm,DNAResult&result) {
    DNAsketch<Cell> sketch(bits,cap);
    i64 selected=0;
    if(std::getenv("LIA_NO_DNA_SEED_STORAGE")==nullptr){
        dna_add_sketch(q,n,k,sketch,result.stats[0]);
        dna_add_sketch(t,m,k,sketch,result.stats[0]);
        // A winner on only one axis cannot produce an anchor, vote, or repeat
        // span. Count every winner and store all occurrences of shared keys.
        if(n<=m){
            dna_minimizers(q,n,k,window,terms,sketch,qm,selected);
            dna_minimizers(t,m,k,window,terms,sketch,tm,selected,&qm);
        }else{
            dna_minimizers(t,m,k,window,terms,sketch,tm,selected);
            dna_minimizers(q,n,k,window,terms,sketch,qm,selected,&tm);
        }
    }else{
        for(int axis=0;axis<2;++axis){DNAState stream(axis?t:q,axis?m:n,k,false,terms);DNARecord seed;
            while(stream.next(seed)){sketch.add(seed.key);++result.stats[0];}}
        dna_minimizers(q,n,k,window,terms,sketch,qm,selected);
        dna_minimizers(t,m,k,window,terms,sketch,tm,selected);
    }
    result.stats[1]=result.stats[0]-selected;
}
static int dna_signature_compare(const DNASeeds&a,const DNASeeds&b) {
    if(a.size()!=b.size())return a.size()<b.size()?-1:1;
    for(size_t i=0;i<a.size();++i) {
        auto x=std::tie(a[i].pos,a[i].orientation,a[i].key),y=std::tie(b[i].pos,b[i].orientation,b[i].key);
        if(x!=y)return x<y?-1:1;
    }
    return 0;
}
static void dna_coalesce(std::vector<DNASpan>&spans) {
    std::sort(spans.begin(),spans.end(),[](const auto&a,const auto&b){return std::tie(a.start,a.end)<std::tie(b.start,b.end);});
    size_t used=0;
    for(auto span:spans) {
        if(used&&span.start<=spans[used-1].end)spans[used-1].end=std::max(spans[used-1].end,span.end);
        else spans[used++]=span;
    }
    spans.resize(used);
}
static DNAResult *dna_frontend(const char*q,i64 n,const char*t,i64 m,int k,i64 window,int bits,
        u64 maxocc,u64 maxpairs,u64 maxanchors,bool rescue,double floor,const double*terms,const double*spaced_terms) {
    require(n>=0&&m>=0&&k>=1&&k<=32&&window>0&&bits>=0&&bits<=26&&maxocc>0&&maxocc<UINT32_MAX,
            "DNA frontend arguments");
    auto result=std::make_unique<DNAResult>();DNAMap qm,tm;u64 cap=maxocc+1;
    if(!rescue) {
        if(cap<=255)dna_normal_maps<uint8_t>(q,n,t,m,k,window,bits,cap,terms,qm,tm,*result);
        else dna_normal_maps<uint32_t>(q,n,t,m,k,window,bits,cap,terms,qm,tm,*result);
    } else {
        for(int axis=0;axis<2;++axis)for(int spaced=0;spaced<1+(k==10);++spaced) {
            DNAState stream(axis?t:q,axis?m:n,spaced?12:k,spaced,spaced?spaced_terms:terms);DNARecord seed;
            while(stream.next(seed)) {
                ++result->stats[0];
                if(!axis) {if(seed.entropy>=floor){auto&v=qm[seed.key];if(v.size()<cap)v.push_back(seed);}}
                else if(qm.find(seed.key)!=qm.end()){auto&v=tm[seed.key];if(v.size()<cap)v.push_back(seed);}
            }
        }
    }
    std::vector<u64> keys;
    for(const auto&v:qm)if(tm.find(v.first)!=tm.end())keys.push_back(v.first);
    std::sort(keys.begin(),keys.end());
    struct Family {double weight;u64 key;};std::vector<Family> families;i64 retained=0;
    for(u64 key:keys) {
        const auto&a=qm.at(key);const auto&b=tm.at(key);u64 pairs=u64(a.size())*b.size();
        if(a.size()>maxocc||b.size()>maxocc||pairs>maxpairs) {
            ++result->stats[3];
            for(const auto&s:a)result->repeats[0].push_back({s.pos,s.pos+k});
            for(const auto&s:b)result->repeats[1].push_back({s.pos,s.pos+k});
            if(!rescue)result->stats[1]+=a.size()+b.size();
            continue;
        }
        retained+=a.size()+b.size();
        if(a.size()>=2&&b.size()==1)for(const auto&s:a)result->votes.push_back({key,s.pos,b[0].pos,s.orientation==b[0].orientation?1:-1});
        double complexity=std::min(a[0].entropy,b[0].entropy),penalty=std::max(1.0,std::log2(1.0+pairs));
        double weight=rescue?std::max(.05,complexity/(2.0*penalty)):std::max(.05,complexity/2.0)/penalty;
        families.push_back({weight,key});
    }
    if(rescue)result->stats[1]=std::max(i64(0),result->stats[0]-retained);
    std::sort(families.begin(),families.end(),[](const auto&a,const auto&b){return a.weight!=b.weight?a.weight>b.weight:a.key<b.key;});
    for(auto family:families) {
        if(result->anchors.size()>=maxanchors)break;
        const auto&a=qm.at(family.key);const auto&b=tm.at(family.key);
        u64 count=u64(a.size())*b.size(),keep=std::min(count,maxanchors-result->anchors.size());
        i64 span=rescue&&k<32&&(family.key&(u64(1)<<(2*k)))?12:k;
        auto emit=[&](u64 x,u64 y){result->anchors.push_back({a[x].pos,b[y].pos,a[x].orientation==b[y].orientation?1:-1,family.weight,family.key,span});};
        int signature=dna_signature_compare(a,b);
        if(signature==0) {
            if(keep>=count){for(u64 x=0;x<a.size();++x)for(u64 y=0;y<b.size();++y)emit(x,y);}
            else {
                u64 diagonal=std::min(u64(a.size()),keep);
                while((keep-diagonal)%2||(keep-diagonal)/2>u64(a.size())*(a.size()-1)/2)--diagonal;
                for(u64 i=0;i<diagonal;++i)emit(i,i);
                u64 left=(keep-diagonal)/2;
                for(u64 x=0;x<a.size()&&left;++x)for(u64 y=x+1;y<a.size()&&left;++y){emit(x,y);emit(y,x);--left;}
            }
        } else {
            bool transpose=signature>0;u64 second=transpose?a.size():b.size(),stride=1;
            if(keep<count){stride=count/2+1;while(std::gcd(stride,count)!=1)++stride;}
            for(u64 sample=0;sample<keep;++sample){u64 index=u64(__uint128_t(sample)*stride%count),x=index/second,y=index%second;emit(transpose?y:x,transpose?x:y);}
        }
        result->stats[2]+=keep;
    }
    std::sort(result->anchors.begin(),result->anchors.end(),[](const auto&a,const auto&b){
        return std::make_tuple(a.q,a.t,-a.strand,a.key)<std::make_tuple(b.q,b.t,-b.strand,b.key);});
    for(auto &spans:result->repeats)dna_coalesce(spans);
    return result.release();
}
extern "C" {
void *lia_dna_frontend(const char*q,i64 n,const char*t,i64 m,int k,i64 window,int bits,u64 maxocc,u64 maxpairs,u64 maxanchors,
        int rescue,double floor,const double*terms,const double*spaced_terms) {
    try{return dna_frontend(q,n,t,m,k,window,bits,maxocc,maxpairs,maxanchors,rescue,floor,terms,spaced_terms);}CATCH_RETURN(nullptr)
}
int lia_dna_front_view(void*p,const DNAAnchor**anchors,const DNAVote**votes,const DNASpan**qr,const DNASpan**tr,i64*sizes,i64*stats) {
    try{require(p,"DNA result handle");auto&r=*static_cast<DNAResult*>(p);
        *anchors=r.anchors.data();*votes=r.votes.data();*qr=r.repeats[0].data();*tr=r.repeats[1].data();
        sizes[0]=r.anchors.size();sizes[1]=r.votes.size();sizes[2]=r.repeats[0].size();sizes[3]=r.repeats[1].size();
        std::copy(r.stats,r.stats+4,stats);return 0;}CATCH_RETURN(-1)
}
void lia_dna_front_free(void*p){delete static_cast<DNAResult*>(p);}
}
