// Rescue is capacity-one, so the query slot uniquely identifies a full pair.
// A separate target index handles target conflicts without storing another Pair.
inline bool dense_rescue_enabled(std::size_t nq,std::size_t nt){
    // Avoid per-base dense storage on very long or unsupported inputs.
    return nq<=2000000&&nt<=2000000&&std::getenv("LIA_NO_DENSE_ANCHOR_RESCUE")==nullptr;
}

class DenseRescueMatching {
    std::vector<std::int32_t> targets_,initial_,queries_;
    std::vector<bool> reverse_,initial_reverse_;
    std::vector<std::int32_t> protected_targets_;
    i64 current_size_=0,initial_size_=0;

public:
    DenseRescueMatching(i64 nq,i64 nt,const RelationPaths& paths)
        :targets_(nq,-1),queries_(nt,-1),reverse_(nq){
        for(const auto& path:paths){
            dna::runs(path,[&](i64 x,i64 v,i64 length,char op){
                if(op=='I'||op=='D') return;
                for(i64 offset=0;offset<length;++offset){
                    const Pair p{x+offset,path.reverse?-v-1-offset:v+offset,path.reverse?1:0};
                    if(p.q<0||p.q>=nq||p.t<0||p.t>=nt)
                        throw std::invalid_argument("Baseline coordinates outside FASTA");
                    if(contains(p)) continue;
                    if(targets_[p.q]!=-1||queries_[p.t]!=-1)
                        throw std::invalid_argument("Baseline is not capacity one");
                    insert(p);
                }
            });
        }
        initial_=targets_;
        initial_reverse_=reverse_;
        initial_size_=current_size_;
    }

    Pair query(i64 x)const{
        if(x<0||std::size_t(x)>=targets_.size()||targets_[x]<0) return {-1,-1,0};
        return {x,targets_[x],reverse_[x]?1:0};
    }

    Pair target(i64 y)const{
        return (y<0||std::size_t(y)>=queries_.size())?Pair{-1,-1,0}:query(queries_[y]);
    }

    bool contains(Pair p)const{
        return p.t>=0&&query(p.q)==p;
    }

    void protect(const std::vector<Anchor>& anchors,i64 nt){
        protected_targets_.assign(targets_.size(),0);
        for(auto a:anchors) for(i64 x=a.a;x<a.b;++x){
            const i64 v=a.c+x-a.a,y=a.reverse?nt-1-v:v;
            protected_targets_[x]=std::int32_t(a.reverse?-(y+1):y+1);
        }
    }

    bool protected_pair(Pair p)const{
        return protected_targets_[p.q]==(p.strand?-(p.t+1):p.t+1);
    }

    template<class Visitor> void for_each(Visitor visit)const{
        for(i64 x=0;x<i64(targets_.size());++x)
            if(targets_[x]>=0) visit(query(x));
    }

    void insert(Pair p){
        if(targets_[p.q]!=-1||queries_[p.t]!=-1)
            throw std::logic_error("Candidate violates capacity one");
        targets_[p.q]=std::int32_t(p.t);
        queries_[p.t]=std::int32_t(p.q);
        reverse_[p.q]=bool(p.strand);
        ++current_size_;
    }

    void erase(Pair p){
        if(!contains(p)||queries_[p.t]!=p.q)
            throw std::logic_error("Candidate does not remove an existing pair");
        targets_[p.q]=queries_[p.t]=-1;
        --current_size_;
    }

    std::pair<i64,i64> changes()const{
        i64 retained=0;
        for(std::size_t x=0;x<initial_.size();++x)
            if(initial_[x]>=0&&initial_[x]==targets_[x]&&initial_reverse_[x]==reverse_[x]) ++retained;
        return {current_size_-retained,initial_size_-retained};
    }

    RelationPaths compress()const{
        RelationPaths paths;
        auto write=[&](i64 qs,i64 qe,i64 first_t,i64 last_t,bool reverse){
            const auto length=qe-qs;
            paths.push_back({qs,qe,std::min(first_t,last_t),std::max(first_t,last_t)+1,reverse,
                             std::to_string(length)+"M","structural-representative-"+std::to_string(paths.size())});
        };
        i64 start=-1;
        Pair previous{-1,-1,0};
        for_each([&](Pair p){
            if(start<0||p.q!=previous.q+1||p.strand!=previous.strand||
               p.t!=previous.t+(p.strand?-1:1)){
                if(start>=0) write(start,previous.q+1,targets_[start],previous.t,bool(previous.strand));
                start=p.q;
            }
            previous=p;
        });
        if(start>=0) write(start,previous.q+1,targets_[start],previous.t,bool(previous.strand));
        return paths;
    }
};

class TreeRescueMatching {
    std::set<Pair> current_,initial_,protected_;
    PairIndex by_query_,by_target_;

    static Pair lookup(const PairIndex& index,i64 coordinate){
        const auto it=index.find(coordinate);
        return it==index.end()?Pair{-1,-1,0}:it->second;
    }

public:
    TreeRescueMatching(i64,i64,const RelationPaths& paths):current_(pair_set(paths)),initial_(current_){
        for(auto p:current_){by_query_.emplace(p.q,p);by_target_.emplace(p.t,p);}
        if(by_query_.size()!=current_.size()||by_target_.size()!=current_.size())
            throw std::invalid_argument("Baseline is not capacity one");
    }

    Pair query(i64 x)const{return lookup(by_query_,x);}
    Pair target(i64 y)const{return lookup(by_target_,y);}
    bool contains(Pair p)const{return current_.count(p)!=0;}
    bool protected_pair(Pair p)const{return protected_.count(p)!=0;}
    template<class Visitor> void for_each(Visitor visit)const{for(auto p:current_) visit(p);}

    void protect(const std::vector<Anchor>& anchors,i64 nt){
        for(auto a:anchors) for(i64 x=a.a;x<a.b;++x){
            const i64 y=a.c+x-a.a;
            protected_.insert({x,a.reverse?nt-1-y:y,a.reverse});
        }
    }

    void insert(Pair p){by_query_[p.q]=p;by_target_[p.t]=p;current_.insert(p);}
    void erase(Pair p){by_query_.erase(p.q);by_target_.erase(p.t);current_.erase(p);}

    std::pair<i64,i64> changes()const{
        if(by_query_.size()!=current_.size()||by_target_.size()!=current_.size())
            throw std::logic_error("Candidate violates capacity one");
        if(reuse_anchor_tables){
            i64 retained=0;
            auto old=initial_.begin();
            for(const auto p:current_){
                while(old!=initial_.end()&&*old<p) ++old;
                if(old!=initial_.end()&&*old==p) ++retained;
            }
            return {i64(current_.size())-retained,i64(initial_.size())-retained};
        }
        i64 added=0,removed=0;
        for(auto p:current_) added+=!initial_.count(p);
        for(auto p:initial_) removed+=!current_.count(p);
        return {added,removed};
    }

    RelationPaths compress()const{return standalone::compressed(current_);}
};
