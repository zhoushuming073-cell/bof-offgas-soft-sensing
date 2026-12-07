import os,sys
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.optimize import minimize
R=Path(__file__).resolve().parent;sys.path.insert(0,os.getenv('CLAIM2_CACHE',str(R.parent/'claim2')));import run as old
H,B,C,D,G=old.H,old.B,old.C,old.D,old.GRID
A=(.03,.3,3.); E=(0.,.1,.3,1.); K=(1.,2.,4.); audit=[]
@lru_cache(None)
def arr(h,d,g):
 a=D[h];u,x=old.feat(h,d);p=x['process'];s=np.c_[x['fusion'][:,p.shape[1]:],np.tile(a['pref'],(len(p),1))];return u,p,s,a['gas'][a['idx'],g]
@lru_cache(None)
def base(tr,h,d,g):return np.maximum(0,np.interp(arr(h,d,g)[0],G,np.mean([old.template(j,d,g) for j in tr],0)))
@lru_cache(None)
def design(tr,d,g):
 X=[];Y=[]
 for h in tr:
  _,p,s,y=arr(h,d,g);k=round(1/D[h]['dt']);X.append(np.c_[p,s][::k]);Y.append((y-base(tuple(j for j in tr if j!=h),h,d,g))[::k])
 mu=np.mean([x.mean(0) for x in X],0);sd=np.maximum(np.sqrt(np.mean([((x-mu)**2).mean(0) for x in X],0)),1e-6);X=[np.c_[np.ones(len(x)),np.clip((x-mu)/sd,-5,5)] for x in X];k=1+arr(tr[0],d,g)[1].shape[1];aa=np.stack([x.T@x/len(x) for x in X]);bb=np.stack([x.T@y/len(y) for x,y in zip(X,Y)]);cc=np.array([np.mean(y*y) for y in Y]);xm=np.stack([x.mean(0) for x in X]);ym=np.array([y.mean() for y in Y]);return mu,sd,k,aa,bb,cc,xm,ym
@lru_cache(None)
def dist(tr,h):
 z=np.stack([D[j]['pref'] for j in tr]);mu=z.mean(0);sd=np.maximum(z.std(0),1e-5);z=(z-mu)/sd;cov=.5*(z.T@z/len(z))+.5*np.eye(len(mu));v=(D[h]['pref']-mu)/sd;return float(np.sqrt(v@np.linalg.solve(cov,v)/len(mu)))
@lru_cache(maxsize=50000)
def coef(tr,d,g,kind,alpha,eps):
 mu,sd,k,aa,bb,cc,xm,ym=design(tr,d,g);a=aa.mean(0);b=bb.mean(0);c=cc.mean();reg=np.ones(len(b));reg[0]=1e-8
 if kind=='proc':
  w=np.zeros(len(b));w[:k]=np.linalg.solve(a[:k,:k]+alpha*np.diag(reg[:k]),b[:k]);return w
 if kind=='ridge' or eps==0:return np.linalg.solve(a+alpha*np.diag(reg),b)
 def fun(w):
  sn=np.sqrt(w[k:]@w[k:]+1e-10);sg=np.r_[np.zeros(k),w[k:]/sn]
  if kind=='A':
   r=np.sqrt(max(w@a@w-2*b@w+c,0)+1e-10);z=r+eps*sn;loss=z*z;grad=2*z*((a@w-b)/r+eps*sg)
  else:
   aw=aa@w;mse=np.einsum('ij,j->i',aw,w)-2*bb@w+cc;m=ym-xm@w;ab=np.sqrt(m*m+1e-10);loss=np.mean(mse+2*eps*sn*ab+eps**2*sn**2);grad=2*(aw-bb).mean(0)+2*eps*(ab.mean()*sg-sn*(m/ab)@xm/len(m))+2*eps**2*sn*sg
  return float(loss+alpha*np.sum(reg*w*w)),grad+2*alpha*reg*w
 r=minimize(fun,coef(tr,d,g,'ridge',alpha,0.),jac=True,method='L-BFGS-B',options={'maxiter':150,'ftol':1e-9,'gtol':1e-5});audit.append((kind,alpha,eps,r.success,r.nit,np.linalg.norm(r.jac,np.inf)));return r.x

def pred(tr,h,d,g,kind,a=.3,e=0.,gate=2.):
 q=base(tr,h,d,g)
 if kind=='mean':return q
 _,p,s,y=arr(h,d,g);mu,sd,k,*_=design(tr,d,g);x=np.c_[np.ones(len(p)),np.clip((np.c_[p,s]-mu)/sd,-5,5)];dm=dist(tr,h)
 if kind in ('ridge','proc'):return np.maximum(0,q+x@coef(tr,d,g,kind,a,0.))
 if kind in ('simple','hard'):
  w=coef(tr,d,g,'ridge',a,0.);f=1/(1+(dm/gate)**2) if kind=='simple' else float(dm<=gate);return np.maximum(0,q+f*(x@w))
 return np.maximum(0,q+x@coef(tr,d,g,kind,a,e*dm))
GR={'mean':[(.3,0.,2.)],'proc':[(a,0.,2.) for a in A],'ridge':[(a,0.,2.) for a in A],'simple':[(a,0.,k) for a in A for k in K],'hard':[(a,0.,k) for a in A for k in K],'A':[(a,e,2.) for a in A for e in E],'B':[(a,e,2.) for a in A for e in E]}
@lru_cache(None)
def choose(tr,g,setting,kind):
 scores=[]
 for pars in GR[kind]:
  r=[]
  for h in tr:
   sub=tuple(j for j in tr if j!=h);d=old.lead(sub,g,setting);r.append(old.r2(arr(h,d,g)[-1],pred(sub,h,d,g,kind,*pars)))
  scores.append(np.mean(r))
 i=int(np.argmax(scores));return GR[kind][i],float(scores[i])
def main():
 rows=[]
 for setting in ('A','30','10','20','45'):
  splits=[('B_to_C',B,C)]+[('mixed_LOHO',tuple(j for j in H if j!=h),(h,)) for h in H]
  if setting in ('A','30'):splits += [(name,tr,test) for tr in combinations(C,4) for name,test in [('C_to_B',B),('C_to_C',tuple(h for h in C if h not in tr))]]
  for split,tr,tests in splits:
   for g in (0,1):
    d=old.lead(tr,g,setting)
    for kind in GR:
     pars,inner=choose(tr,g,setting,kind)
     for h in tests:
      y=arr(h,d,g)[-1];v=pred(tr,h,d,g,kind,*pars);rows.append(dict(setting=setting,split=split,train=';'.join(tr),heat=h,gas=('CO2','CO')[g],model=kind,lead=d,alpha=pars[0],epsilon=pars[1],gate=pars[2],distance=dist(tr,h),inner=inner,r2=old.r2(y,v),rmse=np.sqrt(np.mean((y-v)**2))))
   pd.DataFrame(rows).to_csv(R/'dro_folds.csv',index=False)
  print('DONE',setting,len(rows),len(audit),flush=True);pd.DataFrame(audit,columns=['kind','alpha','eps','success','nit','grad']).to_csv(R/'optimizer_audit.csv',index=False)
  f=pd.DataFrame(rows);f.groupby(['setting','split','gas','model']).agg(r2=('r2','mean'),rmse=('rmse','mean'),worst=('r2','min'),negative=('r2',lambda x:(x<0).sum()),n=('r2','size')).reset_index().to_csv(R/'dro_summary.csv',index=False)
if __name__=='__main__':main()
