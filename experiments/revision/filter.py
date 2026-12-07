"""Fixed-horizon RLS and delayed residual state-space comparison; no target labels for fit."""
import os,sys,time
from pathlib import Path
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.linalg import eigh
from scipy.stats import norm
from sklearn.cross_decomposition import PLSRegression
from sklearn.linear_model import Ridge
from xgboost import XGBRegressor
import torch
from torch import nn
R=Path(__file__).resolve().parent;CACHE=Path(os.getenv('CLAIM2_CACHE',str(R.parent/'claim2')));sys.path.insert(0,str(CACHE));import run as old
H,B,C,D=old.H,old.B,old.C,old.D;G=old.GRID
torch.set_num_threads(1);torch.manual_seed(20261202);np.random.seed(20261202)
def rls(O,t):
 # Exponentially weighted least squares with local intercept, via recursively updated weighted moments.
 # Center at current time to avoid numerical cancellation; half-life 10 s, no future samples.
 W=T=TT=Y=TY=0.;sl=[]
 for i,(x,y) in enumerate(zip(t,O)):
  if i:
   dt=x-t[i-1];a=2**(-dt/10);TT=a*(TT-2*dt*T+dt*dt*W);TY=a*(TY-dt*Y);T=a*(T-dt*W);Y*=a;W*=a
  W+=1;Y+=y;den=TT-T*T/W;sl.append(max(0,(TY-T*Y/W)/den) if den>1e-9 else 0.)
 return np.array(sl)
@lru_cache(None)
def raw(h):
 with np.load(CACHE/(h+'.npz')) as a:return a['O'].copy()
@lru_cache(None)
def data(h,d,kind):
 a=D[h];t=a['t'];idx=a['idx'];i=idx-round(d/a['dt']);assert (t[i]<=t[idx]-d+1e-10).all();O=raw(h);q=rls(O,t);u=np.maximum.accumulate((O-O[0])[i]+d*q[i]) if kind=='rls' else old.feat(h,d)[0];p=u/1000
 X=np.c_[p,p*p,np.maximum(p[:,None]-np.arange(.5,4,.5),0)**2,q[i],t[i]/100,a['q60'][i],a['S'][i],np.tile(a['pref'],(len(i),1))];y=a['gas'][idx];tt=t[idx];step=round(5/a['dt']);pub=np.arange(len(tt))-round(d/a['dt']);last=(pub//step)*step;ok=last>=0;assert np.all(tt[last[ok]]<=tt[ok]-d+1e-10);return u,X,y,tt,last
@lru_cache(None)
def prior(tr,h,d,kind):
 assert h not in tr;V=[]
 for j in tr:
  u=data(j,d,kind)[0];keep=np.r_[True,np.diff(u)>1e-7];V.append(np.stack([np.interp(G,u[keep],D[j]['gk'][D[j]['idx'],g][keep]) for g in range(2)],1))
 u=data(h,d,kind)[0];v=np.mean(V,0);return np.maximum(0,np.stack([np.interp(u,G,v[:,g]) for g in range(2)],1))
@lru_cache(None)
def residuals(tr,d,kind):return {h:data(h,d,kind)[2]-prior(tuple(j for j in tr if j!=h),h,d,kind) for h in tr}
def fixed(v,y,last,gain):
 e=np.zeros_like(v);ok=last>=0;e[ok]=y[last[ok]]-v[last[ok]];return np.maximum(0,v+e*gain)
@lru_cache(None)
def gainfit(tr,d,kind):
 rs=residuals(tr,d,kind);score=[]
 for g in np.arange(0,1.51,.1):
  vals=[]
  for h,e in rs.items():
   _,_,y,_,last=data(h,d,kind);v=y-e;pred=fixed(v,y,last,g);vals.append(((y-pred)**2).mean(0))
  score.append(np.mean(vals,0))
 return np.arange(0,1.51,.1)[np.argmin(score,axis=0)]
@lru_cache(None)
def fit_ou(tr,d,kind,coupled):
 rs=residuals(tr,d,kind);xx=[];yy=[]
 for h,e in rs.items():
  x=e[::round(5/D[h]['dt'])];xx.append(x[:-1]);yy.append(x[1:])
 # equal heat covariance, centered at zero residual; reversible continuous-time OU in whitened space.
 S=np.mean([x.T@x/len(x) for x in xx],0)+np.eye(2)*1e-6;L=np.linalg.cholesky(S);Li=np.linalg.inv(L);cross=np.mean([y.T@x/len(x) for x,y in zip(xx,yy)],0);M=Li@cross@Li.T
 if not coupled:
  S=np.diag(np.diag(S));L=np.linalg.cholesky(S);Li=np.linalg.inv(L);M=np.diag(np.diag(Li@cross@Li.T))
 M=(M+M.T)/2;lam,U=eigh(M);lam=np.clip(lam,.02,.995);return S,L,Li,lam,U

def ou(v,y,t,last,params):
 S,L,Li,lam,U=params;out=v.copy();var=np.tile(np.diag(S),(len(v),1));eye=np.eye(2);mean=np.zeros(2);cov=S.copy();prev=None;lastseen=-1;Rmeas=.05*S
 def trans(dt):return L@((U*(lam**(dt/5)))@U.T)@Li
 for i,j in enumerate(last):
  if j<0:continue
  if j!=lastseen:
   if prev is not None:
    F=trans(t[j]-prev);mean=F@mean;cov=F@cov@F.T+S-F@S@F.T
   K=cov@np.linalg.inv(cov+Rmeas);mean=mean+K@(y[j]-v[j]-mean);cov=(eye-K)@cov@(eye-K).T+K@Rmeas@K.T;prev=t[j];lastseen=j
  F=trans(t[i]-t[j]);out[i]=v[i]+F@mean;var[i]=np.diag(F@cov@F.T+S-F@S@F.T)
 return np.maximum(0,out),np.sqrt(np.maximum(var,1e-10))
# Matched 5 s feedback feature set for all strong baselines, including identical lagged readings.
def bx(h,d):
 u,X,y,t,last=data(h,d,'rls');q=np.zeros((len(y),2));prev=np.zeros_like(q);ok=last>=0;q[ok]=y[last[ok]];lag=round(5/D[h]['dt']);ok2=last>=lag;prev[ok2]=y[last[ok2]-lag];age=np.where(ok,t-t[np.maximum(last,0)],0.);return np.c_[X,q,prev,ok,ok2,age],y
class TCN(nn.Module):
 def __init__(self,p):super().__init__();self.a=nn.Conv1d(p,16,3);self.b=nn.Conv1d(16,16,3,dilation=2);self.o=nn.Conv1d(16,2,1)
 def forward(self,x):x=x.transpose(1,2);x=torch.relu(self.a(nn.functional.pad(x,(2,0))));x=torch.relu(self.b(nn.functional.pad(x,(4,0))));return self.o(x).transpose(1,2)
class GRU(nn.Module):
 def __init__(self,p):super().__init__();self.r=nn.GRU(p,16,batch_first=True);self.o=nn.Linear(16,2)
 def forward(self,x):return self.o(self.r(x)[0])
def strong(tr,tests,d):
 xx=[];yy=[]
 for h in tr:
  x,y=bx(h,d);k=round(1/D[h]['dt']);xx.append(x[::k]);yy.append(y[::k])
 mu=np.mean([x.mean(0) for x in xx],0);sd=np.maximum(np.sqrt(np.mean([((x-mu)**2).mean(0) for x in xx],0)),1e-6);xx=[np.clip((x-mu)/sd,-5,5) for x in xx];X=np.concatenate(xx);Y=np.concatenate(yy);ym=Y.mean(0);ys=np.maximum(Y.std(0),1e-6);W=np.concatenate([np.full(len(x),1/len(x)) for x in xx]);W*=len(W)/W.sum();pred={h:{} for h in tests}
 models={'PLS':PLSRegression(n_components=4,scale=False).fit(X,Y),'ARX':Ridge(alpha=10.).fit(X,Y,sample_weight=W)}
 for g in range(2):models[f'XGB{g}']=XGBRegressor(n_estimators=80,max_depth=3,learning_rate=.05,n_jobs=1,random_state=20261202).fit(X,Y[:,g],sample_weight=W)
 nets={}
 for name,cls in [('TCN',TCN),('GRU',GRU)]:
  torch.manual_seed(20261202);m=cls(X.shape[1]);opt=torch.optim.Adam(m.parameters(),lr=.01,weight_decay=.001)
  # Sequence training at 1 s with equal heat weighting; deterministic order, fixed 15 epochs.
  a=[torch.tensor(x[None],dtype=torch.float32) for x in xx];b=[torch.tensor(((y-ym)/ys)[None],dtype=torch.float32) for y in yy]
  for _ in range(15):
   opt.zero_grad();loss=sum(((m(x)-y)**2).mean() for x,y in zip(a,b))/len(a);loss.backward();opt.step()
  nets[name]=m.eval()
 for h in tests:
  x,y=bx(h,d);x=np.clip((x-mu)/sd,-5,5);start=time.perf_counter();pred[h]['PLS']=(np.maximum(0,models['PLS'].predict(x)),(time.perf_counter()-start)/len(x));start=time.perf_counter();pred[h]['ARX']=(np.maximum(0,models['ARX'].predict(x)),(time.perf_counter()-start)/len(x));start=time.perf_counter();pred[h]['XGB']=(np.maximum(0,np.stack([models[f'XGB{g}'].predict(x) for g in range(2)],1)),(time.perf_counter()-start)/len(x))
  for name,m in nets.items():
   # run at native row cadence; training at 1s, use every other row for .5s data, hold output until next model tick.
   k=round(1/D[h]['dt']);start=time.perf_counter()
   with torch.no_grad():z=m(torch.tensor(x[None,::k],dtype=torch.float32))[0].numpy()*ys+ym
   z=np.maximum(0,z[np.arange(len(x))//k]);pred[h][name]=(z,(time.perf_counter()-start)/len(x))
 return pred

def main():
 rows=[];qa=[]
 for d in (10,20,30,45):
  splits=[('B_to_C',B,C),('C_to_B',C,B)]+([('mixed_LOHO',tuple(j for j in H if j!=h),(h,)) for h in H] if d==30 else [])
  for split,tr,tests in splits:
   assert not set(tr)&set(tests);st=strong(tr,tests,d)
   for h in tests:
    for kind in ('historical','rls'):
     u,X,y,t,last=data(h,d,kind);v=prior(tr,h,d,kind);gain=gainfit(tr,d,kind);start=time.perf_counter();f=fixed(v,y,last,gain);elapsed=(time.perf_counter()-start)/len(y)
     methods={kind+'_open':(v,None,0.),kind+'_constant':(f,None,elapsed)}
     if kind=='rls':
      for coupled in (False,True):
       start=time.perf_counter();p,sd=ou(v,y,t,last,fit_ou(tr,d,kind,coupled));methods['ou_coupled' if coupled else 'ou_scalar']=(p,sd,(time.perf_counter()-start)/len(y))
       for cut in (100,len(y)//2,len(y)-1):
        q,ss=ou(v[:cut],y[:cut],t[:cut],last[:cut],fit_ou(tr,d,kind,coupled));err=max(np.max(abs(q-p[:cut])),np.max(abs(ss-sd[:cut])));assert err<1e-10;qa.append((d,h,coupled,cut,err))
      methods.update({n:(p,None,tm) for n,(p,tm) in st[h].items()})
     for n,(p,sd,tm) in methods.items():
      for g in range(2):
       e=y[:,g]-p[:,g];end=t>=t[-1]-60;rows.append(dict(d=d,split=split,heat=h,gas=('CO2','CO')[g],model=n,r2=old.r2(y[:,g],p[:,g]),rmse=np.sqrt(np.mean(e**2)),end_rmse=np.sqrt(np.mean(e[end]**2)),coverage=np.mean(abs(e)<=1.96*sd[:,g]) if sd is not None else np.nan,end_coverage=np.mean(abs(e[end])<=1.96*sd[end,g]) if sd is not None else np.nan,width=np.mean(3.92*sd[:,g]) if sd is not None else np.nan,us_per_frame=tm*1e6))
    # RLS input prefix invariance. No use of final oxygen/heat duration in the online coordinate.
    O=raw(h);t=D[h]['t'];r=rls(O,t)
    for cut in (20,120,len(t)//2):assert np.max(abs(rls(O[:cut],t[:cut])-r[:cut]))<1e-10
   pd.DataFrame(rows).to_csv(R/'filter_folds.csv',index=False);pd.DataFrame(qa,columns=['d','heat','coupled','cut','maxerr']).to_csv(R/'filter_prefix.csv',index=False);print('DONE',d,split,len(rows),flush=True)
 f=pd.DataFrame(rows);f.groupby(['d','split','gas','model']).agg(r2=('r2','mean'),rmse=('rmse','mean'),end_rmse=('end_rmse','mean'),coverage=('coverage','mean'),end_coverage=('end_coverage','mean'),width=('width','mean'),us_per_frame=('us_per_frame','median')).reset_index().to_csv(R/'filter_summary.csv',index=False)
if __name__=='__main__':main()
