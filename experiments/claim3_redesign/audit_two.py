"""Stratified paired-risk audit at same average label density; approximate CLT intervals."""
import numpy as np,pandas as pd
from audit import frozen,R,CACHE,D,L,U

def main():
 src=pd.read_csv(CACHE/'folds.csv');src=src[(src.setting.astype(str)=='30')&(src.subset=='all')&(src.step==0)&src.model.isin(['mean','fusion'])&src.split.isin(['B_to_C','mixed_LOHO'])]
 rng=np.random.default_rng(20261202);rows=[];reps=1000
 for (split,train,h,gas),z in src.groupby(['split','train','heat','gas']):
  assert len(z)==2;dt=D[h]['dt'];y,b=frozen(z[z.model=='mean'].iloc[0]);_,f=frozen(z[z.model=='fusion'].iloc[0]);g=f-b;n=len(y);delta=(f-y)**2-(b-y)**2;target=delta.mean()
  for sec,m0 in [(10,2),(20,4)]:
   step=round(sec/dt);assert (step-1)*dt<=30;blocks=[np.arange(j,min(j+step,n)) for j in range(0,n,step)]
   for kind in ['direct','base_cv']:
    known=np.zeros(n) if kind=='direct' else g*g;res=delta-known;draws=np.full(reps,known.sum());vs=np.zeros(reps);var=0.;num=0
    for ix in blocks:
     N=len(ix);m=min(m0,N);num+=m
     # Uniform subsets without replacement, independent random keys, each row a draw.
     take=np.argpartition(rng.random((reps,N)),m-1,axis=1)[:,:m];v=res[ix][take];draws+=N*v.mean(1)
     if m<N:
      vs+=N*N*(1-m/N)*v.var(1,ddof=1)/m;var+=N*N*(1-m/N)*res[ix].var(ddof=1)/m
    pred=draws/n;radius=1.96*np.sqrt(vs)/n;err=pred-target;cert=(pred-radius>0)|(pred+radius<0);wrong=(np.sign(pred)!=np.sign(target))
    rows.append(dict(split=split,heat=h,gas=gas,sec=sec,method=kind,queries=num,true_delta=target,bias=err.mean(),rmse=np.sqrt(np.mean(err**2)),true_design_se=np.sqrt(var)/n,estimated_variance_ratio=vs.mean()/var if var>0 else 1.,radius=radius.mean(),coverage=np.mean(abs(err)<=radius+1e-10),certification=cert.mean(),wrong_cert=np.mean(cert&wrong),sign_error=wrong.mean()))
 f=pd.DataFrame(rows);f.to_csv(R/'audit_two_folds.csv',index=False);s=f.groupby(['split','gas','sec','method']).agg(mean_queries=('queries','mean'),mean_rmse=('rmse','mean'),mean_radius=('radius','mean'),mean_coverage=('coverage','mean'),worst_coverage=('coverage','min'),certification=('certification','mean'),wrong_cert=('wrong_cert','mean'),sign_error=('sign_error','mean'),n=('heat','size')).reset_index();s.to_csv(R/'audit_two_summary.csv',index=False);print(s.to_string(index=False),flush=True)
if __name__=='__main__':main()
