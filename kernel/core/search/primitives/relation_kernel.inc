// Parse and canonicalize paired runs.
struct RelationResult {std::vector<RankRun> runs;std::vector<i64> sources,offsets;};
extern "C" {
void *lia_relation_runs(const EvidencePath*paths,i64 n) {try {
    using Span=std::tuple<i64,i64,i64>;
    std::map<std::pair<i64,i64>,std::vector<Span>> groups;
    for(i64 i=0;i<n;++i){const auto&p=paths[i];i64 q=p.qs,v=p.strand==1?p.ts:-p.te,number=0;
        for(i64 j=0;j<p.size;++j){char op=p.cigar[j];if(op>='0'&&op<='9'){number=number*10+op-'0';continue;}
            if(op=='='||op=='X'||op=='M')groups[{p.strand==1?0:1,v-q}].push_back({q,q+number,i});
            q+=number*(op!='D');v+=number*(op!='I');number=0;}}
    struct Item {RankRun run;std::vector<i64> sources;};std::vector<Item> merged;
    for(auto&entry:groups){i64 strand=entry.first.first==0?1:-1,diagonal=entry.first.second;
        auto&spans=entry.second;std::sort(spans.begin(),spans.end());i64 start=-1,end=-1;std::set<i64> sources;
        auto emit=[&](){merged.push_back({{start,end,strand==1?start+diagonal:-(end+diagonal),
            strand==1?end+diagonal:-(start+diagonal),strand},std::vector<i64>(sources.begin(),sources.end())});};
        for(auto [a,b,i]:spans){if(start<0){start=a;end=b;sources={i};}
            else if(a<=end){end=std::max(end,b);sources.insert(i);}
            else{emit();start=a;end=b;sources={i};}}
        if(start>=0)emit();}
    std::stable_sort(merged.begin(),merged.end(),[](const auto&a,const auto&b){
        return std::make_tuple(a.run.qs,a.run.ts,-a.run.strand,a.run.qe)<std::make_tuple(b.run.qs,b.run.ts,-b.run.strand,b.run.qe);});
    auto result=std::make_unique<RelationResult>();result->offsets.push_back(0);
    for(auto&item:merged){result->runs.push_back(item.run);result->sources.insert(result->sources.end(),item.sources.begin(),item.sources.end());result->offsets.push_back(result->sources.size());}
    return result.release();
}CATCH_RETURN(nullptr)}
i64 lia_relation_view(void*p,const RankRun**runs,const i64**sources,const i64**offsets) {try{
    require(p,"relation result");auto&r=*static_cast<RelationResult*>(p);*runs=r.runs.data();*sources=r.sources.data();*offsets=r.offsets.data();return r.runs.size();
}CATCH_RETURN(-1)}
void lia_relation_free(void*p){delete static_cast<RelationResult*>(p);}
}
