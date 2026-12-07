// Native representative sets: original expansion order, budgets and audits.
struct RepAudit {i64 branch,status,fresh,displaced,gain;};
struct RepExchange {i64 branch,gain,before,after,tied;};
struct RepResult {
    std::vector<RankRun> paths;std::vector<RepAudit> audits;std::vector<i64> history;
    std::vector<RepExchange> exchanges;i64 used=0,stored=0,status=0;bool current=false;
};
struct RepLimit {};
extern "C" {
void *lia_representative(const RankRun*runs,const i64*offsets,i64 groups,i64 maxpairs,i64 maxwork) {try{
    require(groups>=1&&maxpairs>=0&&maxwork>=0,"representative arguments");auto result=std::make_unique<RepResult>();
    auto charge=[&](i64 n){if(n>maxwork-result->used)throw RepLimit{};result->used+=n;};
    auto expand=[&](i64 group){std::set<Pair> ps;
        for(i64 i=offsets[group];i<offsets[group+1];++i){auto p=runs[i];
            for(i64 q=p.qs;q<p.qe;++q){charge(1);Pair v{q,p.strand==1?p.ts+q-p.qs:p.te-1-q+p.qs,p.strand==1?0:1};
                if(ps.find(v)==ps.end()){if(result->stored>=maxpairs)throw RepLimit{};++result->stored;ps.insert(v);}}}
        return ps;};
    auto capacity=[&](const std::set<Pair>&ps){charge(ps.size());std::set<i64> qs,ts;
        for(auto p:ps){qs.insert(p.q);ts.insert(p.t);}return qs.size()==ps.size()&&ts.size()==ps.size();};
    struct Candidate {i64 group;std::set<Pair> pairs;bool valid;};std::vector<Candidate> candidates;std::set<Pair> current;
    try {
        current=expand(0);result->current=true;
        if(!capacity(current)){result->status=2;return result.release();}
        for(i64 group=1;group<groups;++group){auto proposed=expand(group);bool valid=!proposed.empty()&&capacity(proposed);
            candidates.push_back({group,std::move(proposed),valid});}
        while(true) {
            charge(current.size());std::unordered_map<i64,Pair> qi,ti;
            for(auto p:current){qi[p.q]=p;ti[p.t]=p;}
            struct Choice {i64 gain,index;std::set<Pair> conflicts;};std::vector<Choice> choices;std::vector<RepAudit> audits;
            for(size_t index=0;index<candidates.size();++index) {
                const auto&c=candidates[index];
                if(!c.valid){audits.push_back({c.group,0,0,0,0});continue;}
                std::set<Pair> conflicts;i64 fresh=0;
                for(auto p:c.pairs){charge(1);fresh+=current.find(p)==current.end();
                    auto a=qi.find(p.q),b=ti.find(p.t);
                    if(a!=qi.end()&&!(a->second==p))conflicts.insert(a->second);
                    if(b!=ti.end()&&!(b->second==p))conflicts.insert(b->second);}
                i64 gain=fresh-i64(conflicts.size());audits.push_back({c.group,fresh?(gain>0?2:3):1,fresh,i64(conflicts.size()),gain});
                if(gain>0)choices.push_back({gain,i64(index),std::move(conflicts)});
            }
            result->audits.insert(result->audits.end(),audits.begin(),audits.end());result->history.push_back(result->audits.size());
            if(choices.empty())break;
            i64 best=0;for(auto&c:choices)best=std::max(best,c.gain);
            i64 tied=0,total=0;Choice*winner=nullptr;
            for(auto&c:choices)if(c.gain==best){++tied;total+=candidates[c.index].pairs.size();}
            charge(total);
            for(auto&c:choices)if(c.gain==best){const auto&a=candidates[c.index].pairs;
                if(!winner||a.size()>candidates[winner->index].pairs.size()||
                   (a.size()==candidates[winner->index].pairs.size()&&a<candidates[winner->index].pairs))winner=&c;}
            i64 before=current.size();auto&c=candidates[winner->index];
            for(auto p:winner->conflicts)current.erase(p);
            current.insert(c.pairs.begin(),c.pairs.end());
            require(i64(current.size())-before==winner->gain,"representative gain invariant");
            result->exchanges.push_back({c.group,winner->gain,before,i64(current.size()),tied});
        }
    }catch(const RepLimit&){result->status=1;}
    if(result->current)result->paths=compress_pairs(current);
    return result.release();
}CATCH_RETURN(nullptr)}
int lia_rep_view(void*p,const RankRun**paths,const RepAudit**audits,const RepExchange**exchanges,const i64**history,i64*sizes,i64*stats) {
    try{require(p,"representative handle");auto&r=*static_cast<RepResult*>(p);*paths=r.paths.data();*audits=r.audits.data();*exchanges=r.exchanges.data();*history=r.history.data();
        sizes[0]=r.paths.size();sizes[1]=r.audits.size();sizes[2]=r.exchanges.size();sizes[3]=r.history.size();
        stats[0]=r.used;stats[1]=r.stored;stats[2]=r.status;stats[3]=r.current;return 0;}CATCH_RETURN(-1)
}
void lia_rep_free(void*p){delete static_cast<RepResult*>(p);}
}