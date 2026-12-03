"""Delayed feedback aggregation and pessimistic loss ledger; H1 exploratory."""
import sys, os, hashlib, json, ast
from pathlib import Path
import numpy as np, pandas as pd
R=Path(__file__).resolve().parent
CACHE=Path(os.getenv('CLAIM2_CACHE',str(R.parent/'claim2')))
sys.path.insert(0,str(CACHE))
import run as old
D=old.D
L,U=0.,100.

def expert(row):
 tr=tuple(row.train.split(';'));h=row.heat;g=('CO2','CO').index(row.gas);d=int(row.lead);assert h not in tr
 a=D[h];y=a['gas'][a['idx'],g];p=old.prior(tr,h,d,g)
 if row.model=='mean':v=p['mean']
 else:
  mode,base,key=row.selected.split('_',2);key=ast.literal_eval(key)
  f=old.fitridge(tr,d,g,mode,base);v=old.pred_ridge(f,old.feat(h,d)[1][mode],None if base=='direct' else p[base])[key]
 v=old.fb(np.maximum(0,v),y,d,a['dt'],row.gain)
 assert abs(old.r2(y,v)-row.r2)<1e-10
 return y,np.clip(v,L,U),int(np.sum((v<L)|(v>U)))

def adapt(y,b,f,dt,d,scale,rho=None,mode='ls',step=5.):
 n=len(y);delay=round(d/dt);stride=round(step/dt);last=-stride
 g=f-b;out=np.empty(n);w=np.empty(n);charges=np.zeros(n);tot=num=den=0.;logodds=np.log(1/9);audit=0.
 for k in range(n):
  pub=k-delay
  while last+stride<=pub:
   last+=stride;j=last;assert 0<=j<k and j<=pub
   decay=2**(-step/60);num=decay*num+g[j]*(y[j]-b[j]);den=decay*den+g[j]**2
   logodds+=.5*((b[j]-y[j])**2-(f[j]-y[j])**2)/scale
   if rho is not None:
    delta=(out[j]-y[j])**2-(b[j]-y[j])**2;assert delta<=charges[j]+1e-8;tot+=delta-charges[j]
  weight=float(np.clip(num/(den+scale),0,1)) if mode=='ls' else float(1/(1+np.exp(-np.clip(logodds,-50,50))))
  if rho is not None:
   budget=rho*scale*(k+1);slack=max(0.,budget-tot)
   a=max(0.,2*g[k]*(b[k]-(L if g[k]>=0 else U)));q=g[k]**2
   cap=2*slack/(a+np.sqrt(a*a+4*q*slack)) if q>0 and slack>0 else (1. if q==0 else 0.)
   weight=min(weight,cap,1.);charges[k]=q*weight**2+a*weight;tot+=charges[k];assert tot<=budget+1e-7
  w[k]=weight;out[k]=b[k]+weight*g[k]
 if rho is not None:
  actual=np.cumsum((out-y)**2-(b-y)**2);audit=float(np.max(actual-rho*scale*np.arange(1,n+1)));assert audit<=1e-7
 return out,w,audit

def main():
 archive=Path(os.getenv('DATA_ZIP',str(R.parent/'Data.zip')))
 with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727'
 src=pd.concat([pd.read_csv(CACHE/name) for name in ['folds.csv','fixed_folds.csv']],ignore_index=True)
 src=src[(src.setting.astype(str).isin(['10','20','30','45']))&(src.subset=='all')&(src.step==5)&src.model.isin(['mean','fusion'])]
 src=src[(src.split.isin(['B_to_C','mixed_LOHO']))|((src.setting.astype(str)=='30')&src.split.isin(['C_to_C','C_to_B']))]
 rows=[];prefix=[]
 for (d,split,train,h,gas),z in src.groupby(['lead','split','train','heat','gas']):
  assert len(z)==2;tr=tuple(train.split(';'));g=('CO2','CO').index(gas);dt=D[h]['dt'];y,b,cb=expert(z[z.model=='mean'].iloc[0]);_,f,cf=expert(z[z.model=='fusion'].iloc[0]);assert np.all((y>=L)&(y<=U))
  scale=max(1e-8,float(np.mean([np.mean((D[j]['gas'][D[j]['idx'],g]-np.maximum(0,old.prior(tuple(k for k in tr if k!=j),j,d,g)['mean']))**2) for j in tr])))
  baseerr=np.mean((b-y)**2);models={'base':(b,np.zeros(len(y)),0.),'fusion':(f,np.ones(len(y)),0.),'half':((b+f)/2,np.full(len(y),.5),0.)}
  for name,mode,rho in [('delay_ls','ls',None),('hedge','hedge',None),('ledger_0','ls',0.),('ledger_5','ls',.05),('ledger_20','ls',.20)]:
   v,w,audit=adapt(y,b,f,dt,d,scale,rho,mode);models[name]=(v,w,audit)
   if d==30 and split=='B_to_C':
    for cut in (round(120/dt),len(y)//2,len(y)-1):
     v2,w2,_=adapt(y[:cut],b[:cut],f[:cut],dt,d,scale,rho,mode);err=max(np.max(abs(v2-v[:cut])),np.max(abs(w2-w[:cut])));assert err<1e-10;prefix.append(dict(heat=h,gas=gas,model=name,cut=cut,maxdiff=err))
  for name,(v,w,audit) in models.items():
   e=(v-y)**2;end=round(60/dt);rows.append(dict(d=d,split=split,train=train,heat=h,gas=gas,model=name,r2=old.r2(y,v),mse=e.mean(),end_rmse=np.sqrt(e[-end:].mean()),excess=e.mean()-baseerr,mean_w=w.mean(),active=(w>1e-8).mean(),max_prefix_budget_violation=audit,scale=scale,clip=cb+cf))
 f=pd.DataFrame(rows);f.to_csv(R/'folds.csv',index=False);s=f.groupby(['d','split','gas','model']).agg(r2=('r2','mean'),mse=('mse','mean'),end_rmse=('end_rmse','mean'),excess=('excess','mean'),mean_w=('mean_w','mean'),active=('active','mean'),worst_r2=('r2','min'),negative=('r2',lambda x:(x<0).sum()),n=('r2','size'),max_violation=('max_prefix_budget_violation','max')).reset_index();s.to_csv(R/'summary.csv',index=False);pd.DataFrame(prefix).to_csv(R/'prefix.csv',index=False)
 print(s.query("gas=='CO2' and split in ['B_to_C','mixed_LOHO']")[['d','split','model','r2','excess','mean_w']].to_string(index=False),flush=True)
 rng=np.random.default_rng(20261202);z=rng.choice([-1.,1.],2000);b=np.full_like(z,50.);f=b+10*z;yp=f.copy();ym=b-10*z;risks=[dict(w=float(w),plus=float(np.mean((b+w*(f-b)-yp)**2-(b-yp)**2)),minus=float(np.mean((b+w*(f-b)-ym)**2-(b-ym)**2))) for w in np.linspace(0,1,11)];x=rng.uniform(0,100,10000);v=rng.uniform(0,100,10000);w=rng.uniform(0,1,10000);g=v-x;formula=(w*g)**2+2*w*g*(x-np.where(g>=0,L,U));exact=np.maximum((x+w*g-L)**2-(x-L)**2,(x+w*g-U)**2-(x-U)**2);err=float(np.max(abs(formula-exact)));assert err<1e-10
 (R/'math.json').write_text(json.dumps(dict(two_world=risks,endpoint_checks=len(x),maxdiff=err),indent=2));print('MATH',err,'ROWS',len(rows),'PREFIX',len(prefix),flush=True)
if __name__=='__main__':main()
