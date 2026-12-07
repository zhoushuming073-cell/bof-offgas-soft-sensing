"""Matched composition protocol f788a070. Reconstruct causal features from claim2_matched, same refocus models."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,re,zipfile,tempfile,hashlib,json,platform,itertools,multiprocessing as mp
from pathlib import Path
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd,scipy,sklearn
from scipy.interpolate import BSpline
from scipy.optimize import nnls
from scipy.signal import savgol_filter
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.cross_decomposition import PLSRegression
from pyxlsb import open_workbook
ROOT=Path(__file__).resolve().parent
@lru_cache(None)
def basis(n,s,dt):
 t=np.arange(n)*dt;k=np.r_[[0.]*4,np.arange(s,t[-1],s),[t[-1]]*4];b=BSpline(k,np.eye(len(k)-4),3,extrapolate=False);a=b.antiderivative();A=a(t)-a(0);return A,b(t),np.diff(np.eye(A.shape[1]),n=2,axis=0)
def fit(O,dt):
 A,B,D=basis(len(O),5.,dt);y=O-O[0];w=np.ones(len(O))
 for _ in range(2):
  X=np.vstack([A*np.sqrt(w)[:,None],np.sqrt(10.)*D]);Y=np.r_[y*np.sqrt(w),np.zeros(len(D))];c=nnls(X,Y,maxiter=500)[0];r=y-A@c;m=np.median(r);sd=max(1.4826*np.median(abs(r-m)),.1);w=np.minimum(1.,1.345*sd/np.maximum(abs(r-m),1e-9))
 return B@c,O[0]+A@c
def process(o,dt):
 q=np.zeros(len(o));oh=np.empty(len(o));oh[0]=o[0]
 for i in range(1,len(o)):
  j=max(0,i-int(30/dt));qq,oo=fit(o[j:i+1],dt);q[i]=qq[-1];oh[i]=oo[-1]
 O=np.maximum.accumulate(np.maximum(oh-oh[0],0));t=np.arange(len(o))*dt;j=np.maximum(0,np.arange(len(o))-round(60/dt));q60=(O-O[j])/np.maximum(t-t[j],dt)
 idx=np.arange(round(60/dt),len(o));i=idx-round(30/dt);t=t[i];O=O[i];q=q[i];q60=q60[i];u=np.maximum.accumulate(O+1.25*30*O/np.maximum(t,1));p=u/1000
 X=np.c_[p,p*p,p*p*p,np.maximum(p[:,None]-np.arange(.5,4,.5),0)**2,q,q60,O/np.maximum(t,1),t/100,q*p,q60*p];assert X.shape[1]==16
 return X,idx,i

def load_one(args):
 archive,name=args;h=re.search(r'6[BC]\d+',name)[0];dt=1. if h=='6C02057' else .5
 cache=ROOT/('cache_'+h+'.npz')
 if cache.exists():
  with np.load(cache) as f:return h,tuple(f[str(i)] for i in range(5))
 with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as tmp:
  path=Path(tmp)/'data.xlsb';path.write_bytes(z.read(name))
  with open_workbook(path) as book,book.get_sheet(1) as sheet:
   it=sheet.rows();header=[c.v for c in next(it)];a=np.array([[c.v for c in row] for row in it],dtype=float)
 assert a.shape[1]==2051 and np.isfinite(a).all() and np.all(np.diff(a[:,0])==1)
 w=np.array(header[1:-3],float);assert np.all(np.diff(w)>0)
 o=a[:,-3];P,idx,i=process(o,dt);Y=a[idx,-2:];x=a[i,1:-3];g=np.linspace(345,1015,256)
 raw=np.stack([np.interp(g,w,t) for t in x]);mask=x<65535;assert mask.any(1).all();grid=np.stack([np.interp(g,w[k],t[k]) for t,k in zip(x,mask)])
 P2,_,_=process(o[:len(o)//2],dt);assert np.max(abs(P[:len(P2)]-P2))<1e-10
 result=(P,Y,raw,grid,np.arange(0,len(Y),round(1/dt)))
 np.savez(cache,**{str(i):v for i,v in enumerate(result)})
 print('loaded',h,len(Y),flush=True);return h,result
def prep(x,ref):
 z=x-x.mean(1,keepdims=True);u=ref-ref.mean();slope=(z*u).sum(1,keepdims=True)/(u@u)
 return dict(grid=x,SNV=z/np.maximum(z.std(1,keepdims=True),1e-8),MSC=ref.mean()+z/np.where(abs(slope)<1e-8,1,slope),SG=savgol_filter(x,11,2,deriv=1,delta=670/255,axis=1,mode='nearest'))
def learner(kind,X,Y):
 m=make_pipeline(StandardScaler(),Ridge(alpha=.3*len(X))) if kind=='ridge' else PLSRegression(n_components=8)
 return m.fit(X,Y)
def worker(task):
 direction,S,T,valid,tr,scheme=task;data=DATA;k=len(tr)
 P={h:data[h][0] for h in S+T};Y={h:data[h][1] for h in S+T};raw={h:data[h][2] for h in S+T};grid={h:data[h][3] for h in S+T};I={h:data[h][4] for h in S+T}
 if scheme=='equal':
  m=min(len(I[h]) for h in S);I={h:I[h][np.linspace(0,len(I[h])-1,m,dtype=int)] for h in S}
 stack=lambda d:np.vstack([d[h][I[h]] for h in tr]);y=stack(Y);xp=stack(P);ref=stack(grid).mean(0);Z={h:dict(raw=raw[h],**prep(grid[h],ref)) for h in S+T};out=[]
 assert not set(tr)&set(T+(valid,))
 for kind in ['ridge','pls']:
  bm=learner(kind,xp,y);bs={h:np.clip(bm.predict(P[h]),0,100) for h in (valid,)+T}
  for method in ['raw','grid','SNV','MSC','SG']:
   x={h:np.c_[P[h],Z[h][method]] for h in S+T};fm=learner(kind,stack(x),y)
   for h in (valid,)+T:
    b=bs[h];f=np.clip(fm.predict(x[h]),0,100);e=Y[h]-b;v=f-b;rb=(e*e).mean(0);rf=((Y[h]-f)**2).mean(0);A=(e*v).mean(0);Q=(v*v).mean(0);D=rb-rf;assert np.max(abs(D-2*A+Q))<1e-9
    n=len(b)//2;short=raw[h][:n] if method=='raw' else prep(grid[h][:n],ref)[method];assert np.max(abs(np.clip(fm.predict(np.c_[P[h][:n],short]),0,100)-f[:n]))<1e-10
    for g,gas in enumerate(['CO2','CO']):out.append([direction,valid,k,'|'.join(tr),scheme,kind,method,gas,'S' if h==valid else 'T',h,len(y),len(b),rb[g],rf[g],D[g],A[g],Q[g],A[g]-.25*Q[g]])
 return out

def main():
 archive=Path(sys.argv[1]);digest=hashlib.sha256(archive.read_bytes()).hexdigest();assert digest=='cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727'
 with zipfile.ZipFile(archive) as z:names=sorted(n for n in z.namelist() if n.endswith('.xlsb'))
 global DATA
 with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context('fork')) as ex:DATA=dict(ex.map(load_one,[(archive,n) for n in names]))
 assert len(DATA)==10 and sum(len(v[1]) for v in DATA.values())==12449
 B=tuple(h for h in sorted(DATA) if h.startswith('6B'));C=tuple(h for h in sorted(DATA) if h.startswith('6C'));tasks=[]
 for direction,S,T in [('BC',B,C),('CB',C,B)]:
  for valid in S:
   for k in range(2,len(S)):
    for tr in itertools.combinations([h for h in S if h!=valid],k):
     for scheme in ['all','equal']:tasks.append((direction,S,T,valid,tr,scheme))
 tasks.sort(key=lambda t: (t[5]!='equal',len(t[4])!=(3 if t[0]=='CB' else 2),t[0],t[3],t[4]))
 rows=[]
 cols='direction valid k train scheme model prep gas domain unit ntrain n rb rf D A Q half'.split()
 partial=ROOT/'partial_units.csv'
 if partial.exists():partial.unlink()
 with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context('fork')) as ex:
  for j,result in enumerate(ex.map(worker,tasks,chunksize=1)):
   rows.extend(result)
   pd.DataFrame(result,columns=cols).to_csv(partial,mode='a',index=False,header=j==0)
   if (j+1)%20==0:print('fits',j+1,'/',len(tasks),flush=True)
 df=pd.DataFrame(rows,columns='direction valid k train scheme model prep gas domain unit ntrain n rb rf D A Q half'.split());df.to_csv(ROOT/'units.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 keys='direction valid k train scheme model prep gas'.split();v=df.groupby(keys+['domain'])[['rb','rf','D','A','Q','half']].mean().unstack('domain');v.columns=[''.join(t) for t in v.columns];v=v.reset_index();v.to_csv(ROOT/'pairs.csv',index=False)
 grouped=[]
 for keys,g in v.groupby('direction valid k scheme model prep gas'.split()):
  p=g[g.DS>0];grouped.append([*keys,len(g),len(p),g.DT.min(),g.DT.max(),p.DT.min(),p.DT.max(),int((p.DT<0).sum()),int((p.DT>0).sum()),bool((p.DT<0).any() and (p.DT>0).any())])
 s=pd.DataFrame(grouped,columns='direction valid k scheme model prep gas n source_positive minT maxT positive_minT positive_maxT reversals retained switch'.split());s.to_csv(ROOT/'groups.csv',index=False)
 (ROOT/'manifest.json').write_text(json.dumps(dict(archive_sha256=digest,protocol='f788a070ea539ab1d7ec9238df2a921157f706c1',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,pandas=pd.__version__,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),n_tasks=len(tasks),n_units=len(df)),indent=2));print(s[(s.scheme=='equal')&(((s.direction=='CB')&(s.k==3))|((s.direction=='BC')&(s.k==2)))].groupby(['direction','gas','model','prep']).switch.sum().to_string(),flush=True)
if __name__=='__main__':main()
