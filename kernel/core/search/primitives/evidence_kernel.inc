#include <unordered_set>
struct EvidencePath {i64 qs,qe,ts,te,strand;const char*cigar;i64 size;};
template<class F>static void cigar_runs(const char*cigar,i64 size,F visit){
    i64 n=0;bool digits=false;
    for(i64 i=0;i<size;++i){char c=cigar[i];if(c>='0'&&c<='9'){require(n<=(std::numeric_limits<i64>::max()-(c-'0'))/10,"CIGAR overflow");n=10*n+c-'0';digits=true;}
        else{require(digits&&(c=='='||c=='X'||c=='M'||c=='I'||c=='D'),"CIGAR syntax");visit(n,c);n=0;digits=false;}}
    require(!digits,"incomplete CIGAR");
}
template<class F>static void columns(const EvidencePath&p,F visit){i64 x=p.qs,y=p.strand==1?p.ts:p.te-1;
    cigar_runs(p.cigar,p.size,[&](i64 n,char op){for(i64 i=0;i<n;++i){visit(x,y,op);x+=op!='D';y+=p.strand*(op!='I');}});
}
struct MatchedSeed {i64 q,t;u64 key;};
struct Matched {std::vector<MatchedSeed> seeds;};
struct CountRow {u64 key,count;};
struct WantedCounts {std::vector<CountRow> rows;};
extern "C" {
void *lia_exact_runs(const char*q,i64 nq,const char*t,i64 nt,const EvidencePath*paths,i64 np,i64 minimum){try{
    using Key=std::pair<i64,i64>;std::map<Key,std::vector<std::pair<i64,i64>>> groups;
    for(i64 pi=0;pi<np;++pi){const auto&p=paths[pi];i64 start=-1,end=-1,tstart=0,previous_x=-1,previous_y=-1;
        auto emit=[&](){if(start>=0){i64 diagonal=p.strand==1?tstart-start:tstart+start;groups[{p.strand==1?0:1,diagonal}].push_back({start,end});start=-1;}};
        columns(p,[&](i64 x,i64 y,char op){bool paired=op=='='||op=='X'||op=='M';if(paired)require(x>=0&&x<nq&&y>=0&&y<nt,"exact run bounds");
            bool ok=paired&&base(q[x])>=0&&q[x]==(p.strand==1?t[y]:complement(t[y]));
            bool contiguous=start<0||(x==previous_x+1&&y==previous_y+p.strand);
            if(!ok||!contiguous)emit();
            if(ok){if(start<0){start=x;tstart=y;}end=x+1;previous_x=x;previous_y=y;}
        });emit();
    }
    auto*out=new RankResult();try{for(auto&kv:groups){auto key=kv.first;auto&spans=kv.second;
        std::sort(spans.begin(),spans.end(),[](auto a,auto b){return a.first!=b.first?a.first<b.first:a.second>b.second;});
        i64 start=-1,end=-1;auto emit=[&](){if(start>=0&&end-start>=minimum){i64 ts=key.first==0?start+key.second:key.second-end+1,te=key.first==0?end+key.second:key.second-start+1;
            out->paths.push_back({start,end,ts,te,key.first==0?1:-1});}};
        for(auto [a,b]:spans){if(start>=0&&a<=end)end=std::max(end,b);else{emit();start=a;end=b;}}emit();
    }
    std::sort(out->paths.begin(),out->paths.end(),[](auto a,auto b){return std::make_tuple(-(a.qe-a.qs),a.qs,a.qe,a.ts,a.te,a.strand==1?0:1)<std::make_tuple(-(b.qe-b.qs),b.qs,b.qe,b.ts,b.te,b.strand==1?0:1);});
    }catch(...){delete out;throw;}return out;
}CATCH_RETURN(nullptr)}
void *lia_matched_seeds(const char*q,i64 nq,const char*t,i64 nt,const EvidencePath*p,int k){try{
    require(k>=1&&k<=32,"matched seed width");auto*out=new Matched();try{
        u64 f=0,r=0,mask=k==32?~u64(0):(u64(1)<<(2*k))-1;i64 valid=0,px=-1,py=-1;
        columns(*p,[&](i64 x,i64 y,char op){bool paired=op=='='||op=='X'||op=='M';if(paired)require(x>=0&&x<nq&&y>=0&&y<nt,"matched seed bounds");
            bool ok=paired&&base(q[x])>=0&&q[x]==(p->strand==1?t[y]:complement(t[y]));
            if(!ok){f=r=valid=0;return;}
            if(valid&&(x!=px+1||y!=py+p->strand))f=r=valid=0;
            int b=base(q[x]);f=((f<<2)|b)&mask;r=(r>>2)|(u64(3-b)<<(2*(k-1)));++valid;px=x;py=y;
            if(valid>=k)out->seeds.push_back({x-k+1,y-p->strand*(k-1),std::min(f,r)});
        });
    }catch(...){delete out;throw;}return out;
}CATCH_RETURN(nullptr)}
i64 lia_matched_view(void*p,const MatchedSeed**rows){auto&r=*static_cast<Matched*>(p);*rows=r.seeds.data();return r.seeds.size();}
void lia_matched_free(void*p){delete static_cast<Matched*>(p);}
void *lia_count_wanted(const char*s,i64 n,const u64*wanted,i64 nw,int k){try{
    require(k>=1&&k<=32&&n>=0&&nw>=0,"wanted seed dimensions");std::unordered_set<u64> wants(wanted,wanted+nw);std::unordered_map<u64,size_t> found;auto*out=new WantedCounts();
    try{u64 f=0,r=0,mask=k==32?~u64(0):(u64(1)<<(2*k))-1;i64 valid=0;
        for(i64 i=0;i<n;++i){int b=base(s[i]);if(b<0){f=r=valid=0;continue;}f=((f<<2)|b)&mask;r=(r>>2)|(u64(3-b)<<(2*(k-1)));++valid;
            if(valid<k)continue;
            u64 key=std::min(f,r);if(wants.find(key)==wants.end())continue;
            auto it=found.find(key);if(it==found.end()){found.emplace(key,out->rows.size());out->rows.push_back({key,1});}
            else if(out->rows[it->second].count<2)++out->rows[it->second].count;
        }
    }catch(...){delete out;throw;}return out;
}CATCH_RETURN(nullptr)}
i64 lia_wanted_view(void*p,const CountRow**rows){auto&r=*static_cast<WantedCounts*>(p);*rows=r.rows.data();return r.rows.size();}
void lia_wanted_free(void*p){delete static_cast<WantedCounts*>(p);}
int lia_path_stats(const char*q,i64 nq,const char*t,i64 nt,const char*cigar,i64 nc,int reverse,i64*counts,i64*order,i64*sizes){try{
    for(i64 i=0;i<nq;++i)if(base(q[i])<0)return 0;
    for(i64 i=0;i<nt;++i)if(base(t[i])<0)return 0;
    std::fill(counts,counts+64,0);std::fill(sizes,sizes+4,0);i64 qi=0,ti=0;
    auto add=[&](int kind,int key){if(!counts[16*kind+key])order[16*kind+sizes[kind]++]=key;++counts[16*kind+key];};
    cigar_runs(cigar,nc,[&](i64 n,char op){if(op=='='||op=='X'||op=='M'){require(qi+n<=nq&&ti+n<=nt,"path statistics bounds");for(i64 i=0;i<n;++i){int a=base(q[qi+i]);int b=base(t[reverse?nt-1-ti-i:ti+i]);if(reverse)b=3-b;if(a==b)add(0,a);else add(1,4*a+b);}}
        else if(op=='I'){require(qi+n<=nq,"path insertion bounds");for(i64 i=0;i<n;++i)add(2,base(q[qi+i]));}
        else{require(ti+n<=nt,"path deletion bounds");for(i64 i=0;i<n;++i){int b=base(t[reverse?nt-1-ti-i:ti+i]);add(3,reverse?3-b:b);}}
        qi+=n*(op!='D');ti+=n*(op!='I');});return 1;
}CATCH_RETURN(-1)}
int lia_null_counts(const char*s,i64 n,int model,i64*counts,i64*rows,i64*order){try{
    std::fill(counts,counts+16,0);std::fill(rows,rows+4,0);int size=0;
    for(i64 i=0;i<n;++i){int b=base(s[i]);require(b>=0,"non-ACGT null input");if(model&&i==0)continue;
        int a=model?base(s[i-1]):0,key=model?4*a+b:b;if(model)++rows[a];if(!counts[key])order[size++]=key;++counts[key];}
    return size;
}CATCH_RETURN(-1)}
}
