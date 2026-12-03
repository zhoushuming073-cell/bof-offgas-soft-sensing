from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import nnls,lsq_linear
from prepare import k2,lag90
import sys,shutil
R=Path(__file__).resolve().parent
SPECS=[('R711',711,20261128,'random'),('R740',740,20261129,'random'),('R763',763,20261130,'random'),('C740',740,20261131,'cluster')]
H='6C02057'
def axis(n,dur,seed,mode):
 rng=np.random.default_rng(seed);total=round(dur*2)+1
 if mode=='random':idx=np.r_[0,np.sort(rng.choice(np.arange(1,total-1),n-2,replace=False)),total-1]
 else:
  gaps=np.ones(n-1,int);rem=total-n
  while rem:
   j=int(rng.integers(n-1));a=min(rem,int(rng.integers(2,5)));gaps[j]+=a;rem-=a
  idx=np.r_[0,np.cumsum(gaps)]
 return idx*.5
def fit(O,t,s,lam,offline=False):
 t=t-t[0];k=np.r_[[0.]*4,np.arange(s,t[-1],s),[t[-1]]*4];b=BSpline(k,np.eye(len(k)-4),3,extrapolate=False);a=b.antiderivative();A=a(t)-a(0);B=b(t);D=np.diff(np.eye(A.shape[1]),n=2,axis=0);y=O-O[0];w=np.ones(len(O))
 for _ in range(2):
  X=np.vstack([A*np.sqrt(w)[:,None],np.sqrt(lam)*D]);Y=np.r_[y*np.sqrt(w),np.zeros(len(D))];c=lsq_linear(X,Y,bounds=(0,np.inf),max_iter=120).x if offline else nnls(X,Y,maxiter=500)[0];r=y-A@c;m=np.median(r);sd=max(1.4826*np.median(abs(r-m)),.1);w=np.minimum(1.,1.345*sd/np.maximum(abs(r-m),1e-9))
 return B@c,O[0]+A@c
def online(O,t):
 q=np.zeros(len(O));oh=np.empty(len(O));oh[0]=O[0]
 for i in range(1,len(O)):
  j=min(i-1,int(np.searchsorted(t,t[i]-30,side='left')));qq,oo=fit(O[j:i+1],t[j:i+1],5.,10.);q[i]=qq[-1];oh[i]=oo[-1]
 return q,oh
if __name__=='__main__':
 for name,dur,seed,mode in SPECS:
  dest=R/name;dest.mkdir(exist_ok=True)
  with np.load(R/(H+'.npz')) as a: raw={k:a[k] for k in a.files}
  O=raw['O'];gas=raw['gas'];t=axis(len(O),dur,seed,mode);q,oh=online(O,t);qoff,_=fit(O,t,10,10,True);gk=np.column_stack([k2(t,gas[:,g]) for g in range(2)]);errs=[]
  for cut in (20,120,len(O)//2,len(O)-1):
   qp,op=online(O[:cut],t[:cut]);errs.append(max(np.max(abs(qp-q[:cut])),np.max(abs(op-oh[:cut]))))
  assert max(errs)<1e-10;raw.update(t=t,dt=.5,q=q,oh=oh,gk=gk,lags=lag90(t,qoff,gk),prefix=errs);np.savez_compressed(dest/(H+'.npz'),**raw)
  for p in R.glob('6*.npz'):
   if p.stem!=H and not (dest/p.name).exists():(dest/p.name).symlink_to(p)
  print(name,len(t),sum(t>=60),max(errs),flush=True)
