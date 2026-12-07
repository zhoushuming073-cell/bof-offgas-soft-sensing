"""Independent exact cone-epigraph check (SciPy SLSQP, not a dedicated conic solver).
Focuses on the original primary A and fixed 30 s, CO2, 6B->6C. No target labels in tuning.
"""
from dro import *
from scipy.optimize import minimize
logs=[]
@lru_cache(None)
def exact(tr,d,g,kind,alpha,eps):
 mu,sd,k,aa,bb,cc,xm,ym=design(tr,d,g);a=aa.mean(0);b=bb.mean(0);c=cc.mean();p=len(b);reg=np.ones(p);reg[0]=1e-8
 w=coef(tr,d,g,'ridge',alpha,0.)
 if eps==0:return w
 sn=np.linalg.norm(w[k:]);J=len(ym)
 if kind=='A':
  r=np.sqrt(max(w@a@w-2*b@w+c,0));x0=np.r_[w,sn+1e-4,r+eps*(sn+1e-4)+1e-4]
  def fun(x):return x[-1]**2+alpha*np.sum(reg*x[:p]**2),np.r_[2*alpha*reg*x[:p],0.,2*x[-1]]
  def con(x):
   w=x[:p];r=np.sqrt(max(w@a@w-2*b@w+c,1e-16));return np.array([x[p]**2-w[k:]@w[k:],x[-1]-r-eps*x[p]])
  def jac(x):
   w=x[:p];r=np.sqrt(max(w@a@w-2*b@w+c,1e-16));return np.array([np.r_[np.zeros(k),-2*w[k:],2*x[p],0],np.r_[-(a@w-b)/r,-eps,1]])
  bounds=[(None,None)]*p+[(0,None)]*2
 else:
  ac=a-xm.T@xm/J;bc=b-(ym@xm)/J;ccc=c-np.mean(ym*ym);m=ym-xm@w;x0=np.r_[w,sn+1e-4,np.abs(m)+eps*(sn+1e-4)+1e-4]
  def fun(x):
   w=x[:p];v=x[p+1:];return w@ac@w-2*bc@w+ccc+np.mean(v*v)+alpha*np.sum(reg*w*w),np.r_[2*(ac@w-bc)+2*alpha*reg*w,0,2*v/J]
  def con(x):
   w=x[:p];m=ym-xm@w;u=x[p];v=x[p+1:];return np.r_[u*u-w[k:]@w[k:],v-m-eps*u,v+m-eps*u]
  def jac(x):
   w=x[:p];return np.vstack([np.r_[np.zeros(k),-2*w[k:],2*x[p],np.zeros(J)],np.c_[xm,np.full(J,-eps),np.eye(J)],np.c_[-xm,np.full(J,-eps),np.eye(J)]])
  bounds=[(None,None)]*p+[(0,None)]*(J+1)
 r=minimize(fun,x0,method='SLSQP',jac=True,bounds=bounds,constraints=[{'type':'ineq','fun':con,'jac':jac}],options={'maxiter':300,'ftol':1e-9});logs.append(dict(kind=kind,alpha=alpha,eps=eps,success=bool(r.success),min_constraint=float(con(r.x).min()),nit=r.nit,obj=r.fun));return r.x[:p]
def epred(tr,h,d,g,kind,a,e):
 _,p,s,y=arr(h,d,g);mu,sd,k,*_=design(tr,d,g);x=np.c_[np.ones(len(p)),np.clip((np.c_[p,s]-mu)/sd,-5,5)];return np.maximum(0,base(tr,h,d,g)+x@exact(tr,d,g,kind,a,e*dist(tr,h)))
rows=[]
for setting in ('A','30'):
 for kind in ('A','B'):
  scores=[]
  for a in A:
   for e in E:
    scores.append((np.mean([old.r2(arr(h,old.lead(tuple(j for j in B if j!=h),0,setting),0)[-1],epred(tuple(j for j in B if j!=h),h,old.lead(tuple(j for j in B if j!=h),0,setting),0,kind,a,e)) for h in B]),a,e))
  v,a,e=max(scores,key=lambda q:q[0]);d=old.lead(B,0,setting)
  for h in C:
   y=arr(h,d,0)[-1];z=epred(B,h,d,0,kind,a,e);rows.append(dict(setting=setting,model=kind,heat=h,alpha=a,epsilon=e,inner=v,r2=old.r2(y,z)))
  pd.DataFrame(rows).to_csv(R/'conic_folds.csv',index=False);pd.DataFrame(logs).to_csv(R/'conic_audit.csv',index=False);print(setting,kind,a,e,np.mean([r['r2'] for r in rows if r['setting']==setting and r['model']==kind]),flush=True)
