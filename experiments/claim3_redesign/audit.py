"""Label-budget audit for frozen open-loop experts; no use of query labels in forecasting."""
import numpy as np,pandas as pd,ast,hashlib,os
from validate import R,CACHE,D,old,L,U

def frozen(row):
 tr=tuple(row.train.split(';'));h=row.heat;g=('CO2','CO').index(row.gas);d=int(row.lead);assert h not in tr
 a=D[h];y=a['gas'][a['idx'],g];p=old.prior(tr,h,d,g)
 if row.model=='mean':v=p['mean']
 else:
  mode,base,key=row.selected.split('_',2);f=old.fitridge(tr,d,g,mode,base);v=old.pred_ridge(f,old.feat(h,d)[1][mode],None if base=='direct' else p[base])[ast.literal_eval(key)]
 v=np.maximum(0,v);assert abs(old.r2(y,v)-row.r2)<1e-10;return y,np.clip(v,L,U)

def main():
 archive=R.parent/'Data.zip'
 with open(os.getenv('DATA_ZIP',str(archive)),'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727'
 src=pd.read_csv(CACHE/'folds.csv');src=src[(src.setting.astype(str)=='30')&(src.subset=='all')&(src.step==0)&src.model.isin(['mean','fusion'])&src.split.isin(['B_to_C','mixed_LOHO'])]
 rng=np.random.default_rng(20261202);rows=[];reps=1000;alpha=.05;mid=(L+U)/2;half=(U-L)/2
 for (split,train,h,gas),z in src.groupby(['split','train','heat','gas']):
  assert len(z)==2;dt=D[h]['dt'];y,b=frozen(z[z.model=='mean'].iloc[0]);_,f=frozen(z[z.model=='fusion'].iloc[0]);g=f-b;n=len(y);assert np.all((y>=L)&(y<=U));target=np.mean((f-y)**2-(b-y)**2);A=np.mean(g*(y-b));B=np.mean(g*g);oracle=float(np.clip(A/B,0,1)) if B else 0.
  c=g*g+2*g*(b-mid);r=-2*g*(y-mid);lo=c-2*half*abs(g);hi=c+2*half*abs(g);actual=c+r
  assert np.max(abs(actual-((f-y)**2-(b-y)**2)))<1e-10
  for sec in (1,2,5,10,20):
   step=round(sec/dt);assert (step-1)*dt<=30;blocks=[np.arange(j,min(j+step,n)) for j in range(0,n,step)]
   # Periodic schedule phase sensitivity; exact range for unmeasured labels under box only.
   for phase in range(step):
    ix=np.arange(phase,n,step);lower=(lo.sum()+np.sum(actual[ix]-lo[ix]))/n;upper=(hi.sum()+np.sum(actual[ix]-hi[ix]))/n
    assert lower-1e-10<=target<=upper+1e-10
    rows.append(dict(split=split,heat=h,gas=gas,sec=sec,method='periodic',phase=phase,queries=len(ix),true_delta=target,oracle_w=oracle,bias=np.mean(actual[ix])-target,rmse=abs(np.mean(actual[ix])-target),variance=np.nan,radius=(upper-lower)/2,coverage=1.,certification=float(lower>0 or upper<0),sign_error=float(np.sign(np.mean(actual[ix]))!=np.sign(target))))
   # Fixed complete trajectory; independent draw per block. PPS minimizes max |g|/p.
   for method in ('uniform','PPS'):
    draws=np.zeros(reps);var=0.;M=[]
    for ix in blocks:
     a=abs(g[ix]);p=np.full(len(ix),1/len(ix)) if method=='uniform' or a.sum()==0 else a/a.sum();nz=p>0
     est=np.divide(r[ix],p,out=np.zeros(len(ix)),where=nz);M.append(float(np.max(a[nz]/p[nz])));var+=max(0.,float(np.sum(p*est**2)-r[ix].sum()**2));draws+=est[rng.choice(len(ix),reps,p=p)]
    pred=(c.sum()+draws)/n;radius=(2*half)*np.sqrt(2*np.log(2/alpha)*np.sum(np.square(M)))/n;error=pred-target
    rows.append(dict(split=split,heat=h,gas=gas,sec=sec,method=method,phase=-1,queries=len(blocks),true_delta=target,oracle_w=oracle,bias=error.mean(),rmse=np.sqrt(np.mean(error**2)),variance=var/n**2,radius=radius,coverage=np.mean(abs(error)<=radius+1e-10),certification=np.mean((pred-radius>0)|(pred+radius<0)),sign_error=np.mean(np.sign(pred)!=np.sign(target))))
 f=pd.DataFrame(rows);f.to_csv(R/'audit_folds.csv',index=False);s=f.groupby(['split','gas','sec','method']).agg(mean_queries=('queries','mean'),mean_rmse=('rmse','mean'),mean_radius=('radius','mean'),mean_variance=('variance','mean'),coverage=('coverage','mean'),certification=('certification','mean'),sign_error=('sign_error','mean'),n=('heat','size')).reset_index();s.to_csv(R/'audit_summary.csv',index=False);print(s.query("sec==5").to_string(index=False),flush=True)
if __name__=='__main__':main()
