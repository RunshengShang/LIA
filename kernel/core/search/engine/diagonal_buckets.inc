// Indices preserve the original (q,t,key) ordering within each diagonal bin.
// All offsets and hit storage are reused across frame groups.
struct DenseDiagonalBuckets {
    std::vector<std::int32_t> bins;
    std::vector<std::size_t> boundaries, next;
    std::vector<Hit> values;

    bool prepare(const std::vector<Hit>& hits, i64 width) {
        if(hits.empty() || width<=0) return false;
        bins.resize(hits.size());
        auto first=std::numeric_limits<std::int32_t>::max();
        auto last=std::numeric_limits<std::int32_t>::min();
        for(std::size_t i=0;i<hits.size();++i){
            const auto bin=std::int32_t(floor_div(hits[i].q-hits[i].t,width));
            bins[i]=bin;
            first=std::min(first,bin);
            last=std::max(last,bin);
        }
        const auto span=std::size_t(i64(last)-first+1);
        if(span>262144 || (span>256 && (span-256)/4>hits.size())) return false;

        // Empty bins at both ends make the three neighbor lookups in bounds.
        boundaries.assign(span+3,0);
        for(auto& bin:bins){
            bin=std::int32_t(i64(bin)-first+1);
            ++boundaries[bin+1];
        }
        for(std::size_t i=1;i<boundaries.size();++i) boundaries[i]+=boundaries[i-1];
        next.assign(boundaries.begin(),boundaries.end());
        values.resize(hits.size());
        for(std::size_t i=0;i<hits.size();++i) values[next[bins[i]]++]=hits[i];
        return true;
    }
};
