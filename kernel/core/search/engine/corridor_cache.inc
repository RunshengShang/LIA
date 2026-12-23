// Cache keys cover every base inspected by the bounded DP kernel. A sampled
// hash chooses a slot only; both complete input slices must compare equal.
inline competitive::Alignment cached_corridor_piece(std::string_view q,std::string_view t){
    size_t m=std::min({q.size(),size_t(160),t.size()+16});
    size_t n=std::min({t.size(),size_t(160),m+16});
    if(m<16 || n<16)return corridor_piece(q,t);
    q=q.substr(0,m);t=t.substr(0,n);
    struct Slot{
        std::array<char,160> q,t;
        uint16_t m=0,n=0;
        competitive::Alignment answer;
    };
    static LIA_THREAD_OBJECT(slots, std::array<Slot,1024>{});
    auto sample=[](std::string_view s){
        uint64_t a,b;
        std::memcpy(&a,s.data(),8);std::memcpy(&b,s.data()+s.size()-8,8);
        return (a^(b*0x9e3779b97f4a7c15ULL))*0xbf58476d1ce4e5b9ULL;
    };
    uint64_t h=(sample(q)^(sample(t)>>1))*0x94d049bb133111ebULL;
    auto& slot=slots[h>>54];
    if(slot.m==m && slot.n==n && std::memcmp(slot.q.data(),q.data(),m)==0 &&
       std::memcmp(slot.t.data(),t.data(),n)==0)return slot.answer;
    slot.answer=corridor_piece(q,t);slot.m=m;slot.n=n;
    std::memcpy(slot.q.data(),q.data(),m);std::memcpy(slot.t.data(),t.data(),n);
    return slot.answer;
}
