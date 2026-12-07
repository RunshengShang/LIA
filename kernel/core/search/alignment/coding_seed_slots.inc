// The existing five-residue exact key can be enumerated in base 20. Seed
// eligibility depends only on its constituent residues, so the target can
// look up a compact rolling key without recounting residue diversity.
template<class Visit> void visit_exact_words(const std::string& peptide,Visit visit){
    std::uint32_t key=0;
    int valid=0;
    for(int end=0;end<int(peptide.size());++end){
        const unsigned amino=ns_tab_aa20[static_cast<unsigned char>(peptide[end])];
        if(amino>=20){key=0;valid=0;continue;}
        key=(key%160000U)*20+amino;
        if(valid<5) ++valid;
        if(valid==5) visit(key,end-4);
    }
}

struct ExactSeedSlots {
    struct Slot {
        std::uint32_t key=UINT32_MAX,head=0;
        unsigned char query_count=0,target_count=0;
    };
    struct Site {std::uint32_t encoded,previous;};
    std::vector<Slot> slots;
    std::vector<Site> sites;
    std::array<std::vector<std::uint32_t>,6> query_slots;

    std::size_t slot(std::uint32_t key) const {
        auto hash=key;
        hash^=hash>>16;hash*=0x7feb352dU;hash^=hash>>15;hash*=0x846ca68bU;hash^=hash>>16;
        const auto mask=slots.size()-1;
        auto index=std::size_t(hash)&mask;
        while(slots[index].key!=UINT32_MAX&&slots[index].key!=key)index=(index+1)&mask;
        return index;
    }

    // Prepare all admissions and sites before invoking any side-effectful
    // callbacks. Oversized inputs can still use the existing sorted path.
    bool prepare(const std::vector<cds_discovery::Frame>& qf,const std::vector<cds_discovery::Frame>& tf,int cap){
        if(cap<0||cap>32) return false;
        if(cap==0) return true;
        constexpr std::size_t max_slots=1U<<21,max_sites=1U<<21;
        std::size_t query_starts=0;
        for(const auto& f:qf)if(f.peptide.size()>4)query_starts+=f.peptide.size()-4;
        if(query_starts>max_slots/2) return false;
        for(const auto& f:tf)if(f.peptide.size()>(UINT32_MAX>>3))return false;
        auto capacity=std::size_t(16);
        while(capacity<query_starts*2)capacity*=2;
        slots.resize(capacity);
        for(int f=0;f<6;++f){
            const auto& peptide=qf[f].peptide;
            auto& lookup=query_slots[f];
            if(peptide.size()<=4) continue;
            lookup.assign(peptide.size()-4,UINT32_MAX);
            visit_exact_words(peptide,[&](std::uint32_t key,int x){
                // Preserve the same invalid alphabet and 3-residue diversity
                // gate. Only first observations need to validate diversity.
                const auto i=slot(key);
                auto& value=slots[i];
                if(value.key==UINT32_MAX){
                    if(cds_discovery::key(peptide,x,5)==UINT32_MAX)return;
                    value.key=key;
                }
                if(value.query_count<=cap)++value.query_count;
                lookup[x]=std::uint32_t(i);
            });
        }
        bool over_memory=false;
        for(int f=0;f<6&&!over_memory;++f){
            visit_exact_words(tf[f].peptide,[&](std::uint32_t key,int x){
                if(over_memory)return;
                auto& value=slots[slot(key)];
                if(value.key!=key||value.query_count>cap||value.target_count>cap)return;
                if(++value.target_count>cap)return;
                if(sites.size()==max_sites){over_memory=true;return;}
                sites.push_back({(std::uint32_t(x)<<3)|std::uint32_t(f),value.head});
                value.head=std::uint32_t(sites.size());
            });
        }
        return !over_memory;
    }

    template<class Emit> void emit(int cap,Emit emit_hit) const {
        for(int f=0;f<6;++f){
            const auto& lookup=query_slots[f];
            for(int x=0;x<int(lookup.size());++x){
                if(lookup[x]==UINT32_MAX) continue;
                const auto& value=slots[lookup[x]];
                if(value.query_count>cap||value.target_count>cap||!value.head)continue;
                // Links go newest to oldest. Reverse this short list to match
                // the old stable (target frame, offset) order for equal keys.
                std::array<std::uint32_t,32> ordered;
                auto n=std::size_t(0);
                for(auto h=value.head;h;h=sites[h-1].previous)ordered[n++]=sites[h-1].encoded;
                while(n){const auto target=ordered[--n];emit_hit(f,int(target&7U),x,int(target>>3));}
            }
        }
    }
};
