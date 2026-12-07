struct ExactHit {u64 key,own_count,other_count;Occ own,other;};
struct ExactHits {std::vector<ExactHit> hits;i64 counts[7]={};};
extern "C" {
void *lia_exact_hits(void*p,i64 maxocc,i64 maxperkey,i64 maxhits){try{
    require(p&&maxocc>0&&maxperkey>0&&maxhits>0,"exact seed bounds");auto &index=*static_cast<PairIndex*>(p);auto*out=new ExactHits();
    try{for(const auto&r:index.rows){
        __uint128_t product=__uint128_t(r.own_count)*r.other_count;require(product<=u64(std::numeric_limits<i64>::max()),"exact hit product overflow");
        i64 total=i64(product);out->counts[1]+=total;
        if(std::max(r.own_count,r.other_count)>u64(maxocc)){++out->counts[0];out->counts[2]+=total;continue;}
        i64 cap=std::min(total,maxperkey);out->counts[4]+=total-cap;out->counts[3]+=total>cap;
        i64 available=std::min(cap,maxhits-i64(out->hits.size()));out->counts[5]+=cap-available;
        for(i64 sample=0;sample<available;++sample){u64 pair=cap>1?u64(__uint128_t(sample)*u64(total-1)/u64(cap-1)):0;
            out->hits.push_back({r.key,r.own_count,r.other_count,index.position(r.own_offset+pair/r.other_count),index.position(r.other_offset+pair%r.other_count)});}
    }out->counts[6]=out->hits.size();}catch(...){delete out;throw;}
    return out;
}CATCH_RETURN(nullptr)}
i64 lia_exact_view(void*p,const ExactHit**hits,i64*counts){auto&r=*static_cast<ExactHits*>(p);*hits=r.hits.data();std::copy(r.counts,r.counts+7,counts);return r.hits.size();}
void lia_exact_free(void*p){delete static_cast<ExactHits*>(p);}
}
