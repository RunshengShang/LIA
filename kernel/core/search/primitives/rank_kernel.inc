// Full per-base positional ranking. Included by kernels.cpp, using its exact
// four-direction Fenwick recurrence.
struct RankRun {i64 qs,qe,ts,te,strand;};
struct RankResult {std::vector<RankRun> paths;};
#include <primitives/rank_layout.hpp>
extern "C" {
void *lia_rank(const RankRun*runs,i64 nr,i64 n,i64*support,i64*metadata) {try{
    require(n>=0&&nr>=0,"rank sizes");
    std::vector<i64> q(size_t(n),0),t(size_t(n),0),sources(size_t(n),0);
    i64 at=0;
    for(i64 r=0;r<nr;++r) {
        const auto&p=runs[r];require(p.qs>=0&&p.qe>=p.qs&&p.ts>=0&&p.te>=p.ts,"rank run coordinates");
        require(p.qe-p.qs==p.te-p.ts,"rank run consumes both axes equally");
        for(i64 i=0;i<p.qe-p.qs;++i) {require(at<n,"rank count mismatch");q[at]=p.qs+i;t[at]=p.strand==1?p.ts+i:p.te-1-i;sources[at]=r;++at;}
    }
    require(at==n&&n>0,"rank count mismatch");
    RankLayout layout(q.data(),t.data(),n);
    std::vector<i64> forward(size_t(n),0),backward(size_t(n),0),parents(size_t(n),0),through(size_t(n),0),chosen;
    i64 best=-1,selected_direction=1;
    for(int d:{1,-1}) {
        layout.run(d,false,forward.data(),parents.data());
        i64 last=0;for(i64 i=1;i<n;++i)if(forward[i]>forward[last])last=i;
        metadata[d==1?1:2]=forward[last];
        if(forward[last]>best) {
            best=forward[last];selected_direction=d;chosen.clear();
            for(i64 i=last;i>=0;i=parents[i])chosen.push_back(i);
        }
        layout.run(d,true,backward.data(),parents.data());
        for(i64 i=0;i<n;++i)through[i]=std::max(through[i],forward[i]+backward[i]-1);
    }
    std::vector<uint8_t> in_chosen(size_t(n),0);for(i64 i:chosen)in_chosen[i]=1;
    for(i64 r=0;r<nr;++r){support[4*r]=support[4*r+1]=support[4*r+3]=0;support[4*r+2]=best;}
    for(i64 i=0;i<n;++i) {
        i64*s=support+4*sources[i],loss=best-through[i];s[0]+=in_chosen[i];s[1]+=loss==0;s[2]=std::min(s[2],loss);s[3]=std::max(s[3],loss);
    }
    std::sort(chosen.begin(),chosen.end(),[&](i64 a,i64 b){if(q[a]!=q[b])return q[a]<q[b];if(t[a]!=t[b])return t[a]<t[b];return sources[a]<sources[b];});
    auto result=new RankResult();
    try {
        i64 exceptions=0;
        for(i64 i:chosen) {
            i64 x=q[i],y=t[i],s=runs[sources[i]].strand;exceptions+=s!=selected_direction;
            if(!result->paths.empty()) {
                auto &p=result->paths.back();
                if(p.qe==x&&p.strand==s&&(s==1?p.te==y:p.ts==y+1)) {
                    p.qe=x+1;p.ts=std::min(p.ts,y);p.te=std::max(p.te,y+1);continue;
                }
            }
            result->paths.push_back({x,x+1,y,y+1,s});
        }
        metadata[0]=best;metadata[3]=selected_direction;metadata[4]=exceptions;
    } catch(...) {delete result;throw;}
    return result;
}CATCH_RETURN(nullptr)}
i64 lia_rank_view(void*p,const RankRun**paths){auto&r=*static_cast<RankResult*>(p);*paths=r.paths.data();return r.paths.size();}
void lia_rank_free(void*p){delete static_cast<RankResult*>(p);}
}
