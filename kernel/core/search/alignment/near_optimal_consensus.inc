// Walk the union of all score-qualified paths through the forward matrix.
// An incoming edge loses the difference between the best prefix at its
// destination and the score obtained through that particular predecessor.
// Losses are nonnegative, so a rejected suffix cannot later become eligible.
template<class Cell, class Substitution>
std::set<std::pair<int,int>> near_optimal_consensus(
        const std::vector<Cell>& forward,int m,int n,int band,int optimum,
        int gap_open,int gap_extend,int tolerance,int absent_score,Substitution substitution,
        std::set<std::pair<int,int>>* plausible,std::set<std::pair<int,int>>* strict){
 const int width=2*band+1,unreached=tolerance+1,threshold=absent_score/2;
 const Cell empty{unreached,unreached,unreached};
 std::vector<Cell> row(width,empty),prior(width,empty);
 const auto* frow=forward.data()+std::size_t(m)*width;
 int lo=n-m+band,hi=lo;
 for(int s=0;s<3;++s)if(frow[lo][s]>=optimum-tolerance)row[lo][s]=optimum-frow[lo][s];
 const int open=gap_open+gap_extend;
 std::set<std::pair<int,int>> result;
 for(int i=m;i>0;--i){
  frow=forward.data()+std::size_t(i)*width;
  const auto* fprior=frow-width;
  int prev_lo=width,prev_hi=-1;
  bool may_gap=false,strict_gap=false;
  int last_match=-1,last_strict=-1,hits=0,strict_hits=0;
  auto keep=[&](Cell& destination,int state,int prefix,int through,int base_loss){
   if(prefix<=threshold)return false;
   const int loss=base_loss+through-prefix;
   if(loss>=destination[state])return false;
   destination[state]=loss;
   return true;
  };
  for(int k=hi;k>=lo;--k){
   const int j=i+k-band;
   const Cell loss=row[k];
   row[k]=empty;
   if(loss[0]<=tolerance&&j>0){
    const int match_loss=loss[0];
    last_match=j-1;
    ++hits;
    if(plausible)plausible->emplace(i-1,j-1);
    if(match_loss==0){last_strict=j-1;++strict_hits;}
    const int through=frow[k][0]-substitution(i-1,j-1);
    bool reached=false;
    for(int s=0;s<3;++s)reached|=keep(prior[k],s,fprior[k][s],through,match_loss);
    if(reached){prev_lo=std::min(prev_lo,k);prev_hi=std::max(prev_hi,k);}
   }
   if(loss[1]<=tolerance){
    may_gap=true;
    strict_gap|=loss[1]==0;
    if(k+1<width){
     const int next=k+1;
     const int through=frow[k][1];
     bool reached=keep(prior[next],0,fprior[next][0],through+open,loss[1]);
     reached|=keep(prior[next],1,fprior[next][1],through+gap_extend,loss[1]);
     if(reached){prev_lo=std::min(prev_lo,next);prev_hi=std::max(prev_hi,next);}
    }
   }
   if(loss[2]<=tolerance&&j>0&&k>0){
    const int next=k-1;
    const int through=frow[k][2];
    bool reached=keep(row[next],0,frow[next][0],through+open,loss[2]);
    reached|=keep(row[next],2,frow[next][2],through+gap_extend,loss[2]);
    if(reached)lo=std::min(lo,next);
   }
  }
  if(strict&&!strict_gap&&strict_hits==1)strict->emplace(i-1,last_strict);
  if(!may_gap&&hits==1)result.emplace(i-1,last_match);
  row.swap(prior);
  lo=prev_lo;
  hi=prev_hi;
 }
 return result;
}
