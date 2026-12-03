"""Sharp bounded-label risk identification and oracle acquisition lower bound."""
import numpy as np,pandas as pd
from audit import frozen,R,CACHE,D,L,U

def bound(lo,hi,actual,ix):
 n=len(actual);return ((lo.sum()+np.sum(actual[ix]-lo[ix]))/n,(hi.sum()+np.sum(actual[ix]-hi[ix]))/n)
def main():
 src=pd.read_csv(CACHE/'folds.csv');src=src[(src.setting.astype(str)=='30')&(src.subset=='all')&(src.step==0)&src.model.isin(['mean','fusion'])&src.split.isin(['B_to_C','mixed_LOHO'])]
 rows=[];oracle=[]
 for (split,train,h,gas),z in src.groupby(['split','train','heat','gas']):
  assert len(z)==2;dt=D[h]['dt'];y,b=frozen(z[z.model=='mean'].iloc[0]);_,f=frozen(z[z.model=='fusion'].iloc[0]);g=f-b;n=len(y);actual=(f-y)**2-(b-y)**2;v0=(f-L)**2-(b-L)**2;v1=(f-U)**2-(b-U)**2;lo=np.minimum(v0,v1);hi=np.maximum(v0,v1);delta=actual.mean();assert np.all((actual>=lo-1e-10)&(actual<=hi+1e-10))
  if delta>0:contrib=actual-lo;needed=-lo.sum()
  elif delta<0:contrib=hi-actual;needed=hi.sum()
  else:contrib=np.zeros(n);needed=0.
  if delta==0:k=n+1
  elif needed<0:k=0
  else:k=int(np.searchsorted(np.cumsum(np.sort(contrib)[::-1]),needed,side='right')+1)
  oracle.append(dict(split=split,heat=h,gas=gas,n=n,true_delta=delta,min_oracle_labels=k,min_fraction=k/n))
  for sec in (1,2,5,10,20):
   step=round(sec/dt);assert (step-1)*dt<=30
   block=[np.arange(j,min(j+step,n)) for j in range(0,n,step)];ix=np.array([i[np.argmax(abs(g[i]))] for i in block]);a,b0=bound(lo,hi,actual,ix)
   # Global top-k is a lower bound on the achievable width for this label count, regardless of timing.
   globalix=np.argsort(abs(g))[-len(ix):];c,d=bound(lo,hi,actual,globalix)
   widths=[];sign=[]
   for phase in range(step):
    x=np.arange(phase,n,step);l,u=bound(lo,hi,actual,x);widths.append(u-l);sign.append(l>0 or u<0)
   assert a<=delta+1e-10 and b0>=delta-1e-10 and b0-a<=min(widths)+1e-9
   rows.append(dict(split=split,heat=h,gas=gas,sec=sec,queries=len(ix),fraction=len(ix)/n,true_delta=delta,lower=a,upper=b0,optimal_block_width=b0-a,periodic_mean_width=np.mean(widths),periodic_best_width=min(widths),global_top_width=d-c,certified=int(a>0 or b0<0),periodic_any_certified=int(any(sign)),oracle_min_fraction=k/n))
 f=pd.DataFrame(rows);f.to_csv(R/'budget_folds.csv',index=False);q=pd.DataFrame(oracle);q.to_csv(R/'oracle_budget.csv',index=False);s=f.groupby(['split','gas','sec']).agg(mean_fraction=('fraction','mean'),mean_width=('optimal_block_width','mean'),mean_periodic_width=('periodic_mean_width','mean'),mean_global_width=('global_top_width','mean'),certified=('certified','sum'),n=('heat','size'),median_oracle_fraction=('oracle_min_fraction','median'),min_oracle_fraction=('oracle_min_fraction','min')).reset_index();s.to_csv(R/'budget_summary.csv',index=False);print(s.query('sec==5').to_string(index=False));print(q.groupby(['split','gas']).min_fraction.agg(['min','median','max']).to_string())
if __name__=='__main__':main()
