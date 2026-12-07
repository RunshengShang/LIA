// DNA anchored extension. Preserve visited/rejected-cell counts and traceback.
extern "C" i64 lia_dna_extend(const char*q,i64 m,const char*t,i64 n,i64 band,i64 xdrop,i64 limit,
        char*out,i64 capacity,i64*stats) {try {
    require(m>=0&&n>=0&&m+n<=capacity,"DNA extension buffer");std::fill(stats,stats+5,0);
    if(limit<=0||!m||!n)return 0;
    for(i64 i=0;i<m;++i)if(base(q[i])<0){m=i;break;}
    for(i64 j=0;j<n;++j)if(base(t[j])<0){n=j;break;}
    if(!m||!n)return 0;
    constexpr i64 floor=-1000000000;
    struct Row {i64 lo;std::vector<i64> values;i64 get(i64 j)const{return j>=lo&&u64(j-lo)<values.size()?values[j-lo]:floor;}};
    Row previous{0,{0}};std::vector<std::pair<i64,std::string>> trace;std::string first(1,0);
    i64 cells=1,qseen=0,tseen=0,best=0,bi=0,bj=0;
    for(i64 j=1;j<=std::min({n,band,xdrop/3});++j){if(cells>=limit)break;
        previous.values.push_back(-3*j);first.push_back('D');++cells;tseen=j;}
    trace.push_back({0,std::move(first)});bool exhausted=cells>=limit;
    for(i64 i=1;i<=m;++i){if(exhausted)break;
        i64 lo=std::max(i64(0),i-band),hi=std::min(n,i+band);Row current{lo,std::vector<i64>(size_t(std::max(i64(0),hi-lo+1)),floor)};
        std::string tr(current.values.size(),0);bool any=false;
        for(i64 j=lo;j<=hi;++j){if(cells>=limit){exhausted=true;break;}++cells;qseen=i;tseen=std::max(tseen,j);
            i64 score=previous.get(j)-3;char op='I';
            if(j){i64 deletion=current.get(j-1)-3;if(deletion>=score){score=deletion;op='D';}
                char match=q[i-1]==t[j-1]?'=':'X';i64 diagonal=previous.get(j-1)+(match=='='?2:-2);
                if(diagonal>=score){score=diagonal;op=match;}}
            if(score<best-xdrop)continue;
            current.values[j-lo]=score;tr[j-lo]=op;any=true;
            if(score>best){best=score;bi=i;bj=j;}
        }
        trace.push_back({lo,std::move(tr)});if(!any)break;previous=std::move(current);
    }
    stats[0]=bi;stats[1]=bj;stats[2]=cells;stats[3]=qseen;stats[4]=tseen;
    i64 written=0;while(bi||bj){auto&r=trace.at(size_t(bi));char op=r.second.at(size_t(bj-r.first));require(op!=0,"DNA traceback");
        out[written++]=op;bi-=op!='D';bj-=op!='I';}
    std::reverse(out,out+written);return written;
}CATCH_RETURN(-1)}
