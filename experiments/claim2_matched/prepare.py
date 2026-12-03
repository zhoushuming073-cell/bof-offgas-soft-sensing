import numpy as np, hashlib, re, sys
from pathlib import Path
from zipfile import ZipFile
from tempfile import TemporaryDirectory
from pyxlsb import open_workbook
from scipy.ndimage import uniform_filter1d
from scipy.interpolate import BSpline,PchipInterpolator
from scipy.optimize import nnls,lsq_linear
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parent; ARCH=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT.parent/'Data.zip'
H='6C02057'; PARAM=dict(zip(['6B03205','6B03206','6B03270','6B03271',H,'6C02058','6C02059','6C02060','6C02107','6C02108'],[(20,1),(5,10),(10,10),(5,10),(10,10),(5,10),(10,1),(20,.1),(10,100),(5,100)]))
PHYS=[(586,592,578,585,593,600),(763,773,754,762,782,790),(420,440,408,419,441,452),(515,535,503,514,536,547),(615,625,606,614,626,634),(650,662,640,649,663,672),(775,780,773.2,774.8,780.5,786.5)]
def trailing(x,n):
 s=np.concatenate([np.zeros_like(x[:1]),np.cumsum(x,axis=0)]);j=np.arange(1,len(x)+1);k=np.maximum(0,j-n);return (s[j]-s[k])/(j-k).reshape((-1,)+(1,)*(x.ndim-1))
def lag(x,n):return x[np.maximum(0,np.arange(len(x))-n)]
def spectral(x,wl):
 z=np.log1p(x.astype(float));ps=[];ds=[]
 for k in (1,3,5):
  prev=lag(z,k);r=z-prev;sm=uniform_filter1d(r,9,axis=1,mode='nearest');base=(np.roll(sm,5,axis=1)+np.roll(sm,-5,axis=1))/2;ps.append(prev+base);ds.append(r-base)
 p=np.stack(ps);e=np.stack(ds);gap=np.ptp(p,axis=0);local=uniform_filter1d(abs(e[0]),41,axis=1,mode='nearest');lim=np.maximum(.12,6*1.4826*local);mask=(np.all(e>0,axis=0)|np.all(e<0,axis=0))&(np.min(abs(e),axis=0)>np.maximum(lim,2*gap));mask[:5]=False;mask[:,:40]=False;mask[:,-40:]=False;mask &= x<65535
 for i in np.flatnonzero(mask.any(1)):
  ids=np.flatnonzero(mask[i]);runs=np.split(ids,np.where(np.diff(ids)>1)[0]+1)
  for r in runs:
   if len(r)>25:mask[i,r]=False
 v=x.astype(float).copy();v[mask]=np.expm1(np.mean(p,axis=0)[mask]);assert np.array_equal(v[x>=65535],x[x>=65535]);del z,p,e,ps,ds
 def window(lo,hi):
  ind=np.flatnonzero((wl>lo)&(wl<hi));a=np.searchsorted(wl,lo);b=np.searchsorted(wl,hi);lv=v[:,a-1]+(v[:,a]-v[:,a-1])*(lo-wl[a-1])/(wl[a]-wl[a-1]);rv=v[:,b-1]+(v[:,b]-v[:,b-1])*(hi-wl[b-1])/(wl[b]-wl[b-1]);return np.column_stack([lv,v[:,ind],rv]),np.r_[lo,wl[ind],hi]
 def band(lo,hi):
  vx,wx=window(lo,hi);return np.log1p(np.trapezoid(vx,wx,axis=1)/(hi-lo))
 B=[];C=[];Z=[];P=[]
 for lo,hi in zip(np.linspace(345,1015,33)[:-1],np.linspace(345,1015,33)[1:]):
  vx,wx=window(lo,hi);B.append(np.log1p(np.trapezoid(vx,wx,axis=1)/(hi-lo)));C.append(np.log1p(np.quantile(vx,.95,axis=1))-np.log1p(np.median(vx,axis=1)))
 for lo,hi,ll,lh,rl,rh in PHYS:
  vx,wx=window(lo,hi);vl,_=window(ll,lh);vr,_=window(rl,rh);Z.append(np.log1p(np.trapezoid(vx,wx,axis=1)/(hi-lo)));P.append(np.log1p(np.quantile(vx,.95,axis=1))-.5*(np.log1p(np.median(vl,axis=1))+np.log1p(np.median(vr,axis=1))))
 Z.append(band(550,600)-band(800,850));P.append((x>=65535).mean(1));return np.stack(B,1),np.stack(C,1),np.stack(Z,1),np.stack(P,1)
@lru_cache(None)
def basis(n,s,dt):
 t=np.arange(n)*dt;k=np.r_[[0.]*4,np.arange(s,t[-1],s),[t[-1]]*4];b=BSpline(k,np.eye(len(k)-4),3,extrapolate=False);a=b.antiderivative();A=a(t)-a(0);return A,b(t),np.diff(np.eye(A.shape[1]),n=2,axis=0)
def fit(O,s,lam,dt,offline=False):
 A,B,D=basis(len(O),s,dt);y=O-O[0];w=np.ones(len(O))
 for _ in range(2):
  X=np.vstack([A*np.sqrt(w)[:,None],np.sqrt(lam)*D]);Y=np.r_[y*np.sqrt(w),np.zeros(len(D))];c=lsq_linear(X,Y,bounds=(0,np.inf),max_iter=120).x if offline else nnls(X,Y,maxiter=500)[0];r=y-A@c;m=np.median(r);sd=max(1.4826*np.median(abs(r-m)),.1);w=np.minimum(1.,1.345*sd/np.maximum(abs(r-m),1e-9))
 return B@c,O[0]+A@c
def k2(t,y):
 centers=[t[0]];means=[y[0]]
 for k in np.arange(t[0]+2,t[-1],2):
  take=abs(t-k)<=1
  if take.sum()>=2:centers.append(t[take].mean());means.append(y[take].mean())
 centers.append(t[-1]);means.append(y[-1]);return PchipInterpolator(centers,np.maximum(means,0),extrapolate=False)(t)
def online(O,dt):
 q=np.zeros(len(O));oh=np.empty(len(O));oh[0]=O[0]
 for i in range(1,len(O)):
  j=max(0,i-int(30/dt));qq,oo=fit(O[j:i+1],5.,10.,dt);q[i]=qq[-1];oh[i]=oo[-1]
 return q,oh
def detr(x):
 a=np.column_stack([np.ones(len(x)),np.arange(len(x))]);return x-a@np.linalg.lstsq(a,x,rcond=None)[0]
def lag90(t,q,gas):
 out=[[],[]]
 for start in np.arange(0,t[-1]-90+1e-8,90):
  grid=start+2*np.arange(45);xr=np.interp(grid[:30],t,q)
  for g in range(2):
   x=detr(xr);y=detr(np.interp(grid,t,gas[:,g]));den=x[:-1]@x[:-1];phi=np.clip(x[:-1]@x[1:]/den if den>0 else 0,-.98,.98);x=x[1:]-phi*x[:-1];y=y[1:]-phi*y[:-1]
   if min(x.std(),y.std())<1e-9:continue
   out[g].append(2*int(np.nanargmax([abs(np.corrcoef(x,y[k:k+len(x)])[0,1]) for k in range(16)])))
 return np.array(out)
def one(name):
 h=re.search(r'Heat No\. (\w+)',name)[1];dt=1. if h==H else .5
 with ZipFile(ARCH) as z,TemporaryDirectory() as tmp:
  path=Path(tmp)/'data.xlsb';path.write_bytes(z.read(name))
  with open_workbook(path) as book,book.get_sheet(1) as sheet:
   it=sheet.rows();header=[c.v for c in next(it)];a=np.array([[c.v for c in row] for row in it],dtype=float)
 assert a.shape[1]==2051 and np.isfinite(a).all() and np.all(np.diff(a[:,0])==1);x=a[:,1:-3].astype('f4');wl=np.array(header[1:-3],float);O=a[:,-3];gas=a[:,-2:];t=np.arange(len(O))*dt
 b,c,z,p=spectral(x,wl);q,oh=online(O,dt);qoff,_=fit(O,*PARAM[h],dt,offline=True);gk=np.column_stack([k2(t,gas[:,g]) for g in range(2)]);lags=lag90(t,qoff,gk)
 errs=[]
 for cut in (20,120,len(O)//2,len(O)-1):
  bp,cp,zp,pp=spectral(x[:cut],wl);qp,op=online(O[:cut],dt);errs.append(max(np.max(abs(v-w[:cut])) for v,w in zip((bp,cp,zp,pp,qp,op),(b,c,z,p,q,oh))))
 assert max(errs)<1e-10
 np.savez_compressed(ROOT/(h+'.npz'),O=O,gas=gas,b=b,c=c,z=z,p=p,q=q,oh=oh,gk=gk,dt=dt,lags=lags,prefix=errs);print(h,len(O),max(errs),flush=True)
if __name__=='__main__':
 with ARCH.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727'
 with ZipFile(ARCH) as z:names=[n for n in z.namelist() if n.endswith('.xlsb')]
 assert len(names)==10
 with ProcessPoolExecutor(max_workers=3) as ex:list(ex.map(one,names))
