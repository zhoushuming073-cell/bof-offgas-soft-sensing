from pathlib import Path
import numpy as np,pandas as pd,glob,zipfile,io,hashlib,json
from scipy.io import loadmat
from scipy.signal import savgol_filter
from scipy.interpolate import interp1d
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from scipy.optimize import brentq
from itertools import product
R=Path(__file__).resolve().parent; ROOT=R.parent; rng=np.random.default_rng(20261207)
# All predictions clipped to a source-defined outcome interval; risk is for explicitly clipped response.
def scale(y,p0,p1,lo,hi):
 return tuple(np.clip((np.asarray(v)-lo)/(hi-lo),0,1) for v in (y,p0,p1))
def pack(ids,y,p0,p1,M,ordered=True):
 out=[]
 for h in sorted(set(ids)):
  ii=np.flatnonzero(ids==h); assert len(ii)>=M
  take=ii[np.floor((np.arange(M)+.5)*len(ii)/M).astype(int)]
  out.append((str(h),np.stack([y[take],p0[take],p1[take]],axis=1)))
 return out

def bof():
 # Rebuild archived 30 s source-selected process/SG-D1 residual pair, CO2.
 Z={};grid=np.arange(345,1015.001,.5);bins=np.array_split(np.arange(len(grid)),32)
 def lag(x,k):return x[np.maximum(np.arange(len(x))-k,0)]
 def trailing(x,k):
  z=np.concatenate([np.zeros_like(x[:1]),np.cumsum(x,axis=0,dtype=float)]);i=np.arange(1,len(x)+1);j=np.maximum(i-k,0);return (z[i]-z[j])/(i-j).reshape((-1,)+(1,)*(x.ndim-1))
 for f in sorted((R/'work').glob('6*.npz')):
  h=f.stem;a=np.load(f);dt=1. if h=='6C02057' else .5;n=lambda s:max(1,round(s/dt));O=a['O'].astype(float);O-=O[0];t=np.arange(len(O))*dt;j=np.arange(n(60),len(t));i=j-n(30);q=(O-lag(O,n(5)))/np.maximum(t-lag(t,n(5)),dt);q60=(O-lag(O,n(60)))/np.maximum(t-lag(t,n(60)),dt);u=np.maximum.accumulate(O[i]+1.25*30*O[i]/np.maximum(t[i],1));p=u/1000
  X=np.c_[p,p*p,p*p*p,np.maximum(p[:,None]-np.arange(.5,4,.5),0)**2,q[i],q60[i],O[i]/np.maximum(t[i],1),t[i]/100,q[i]*p,q60[i]*p]
  x=interp1d(a['wl'],a['x'],axis=1,assume_sorted=True)(grid);sg=savgol_filter(x,11,2,deriv=1,delta=.5,axis=1);b=np.column_stack([sg[:,ids].mean(1) for ids in bins]+[sg[:,ids].std(1) for ids in bins]);z=trailing(b,n(15));S=np.c_[z,z-lag(z,n(10)),trailing(b,n(60)),trailing((a['x']>=65535).mean(1),n(15))][i];y=a['gas'][j,0].astype(float);keep=np.r_[True,np.diff(u)>1e-7];Z[h]=(X,np.c_[X,S],y,u,np.interp(np.linspace(0,5000,201),u[keep],y[keep]),round(1/dt))
 def prior(tr,h):return np.interp(Z[h][3],np.linspace(0,5000,201),np.mean([Z[k][4] for k in tr],0))
 def pred(tr,h,mode,alpha):
  X=[Z[k][mode][::Z[k][5]] for k in tr];Y=[(Z[k][2]-prior([l for l in tr if l!=k],k))[::Z[k][5]] for k in tr];mu=np.mean([x.mean(0) for x in X],0);sd=np.maximum(np.sqrt(np.mean([((x-mu)**2).mean(0) for x in X],0)),1e-6);X=[np.c_[np.ones(len(x)),np.clip((x-mu)/sd,-5,5)] for x in X];A=np.mean([x.T@x/len(x) for x in X],0);b=np.mean([x.T@y/len(x) for x,y in zip(X,Y)],0);I=np.eye(len(A));I[0,0]=1e-8;coef=np.linalg.solve(A+alpha*I,b);return np.maximum(0,prior(tr,h)+np.c_[np.ones(len(Z[h][mode])),np.clip((Z[h][mode]-mu)/sd,-5,5)]@coef)
 B=[h for h in Z if h.startswith('6B')];C=[h for h in Z if h.startswith('6C')];hi=max(Z[h][2].max() for h in B);print('BOF scale',hi,flush=True)
 def build(hs,source):
  out=[];raw=[]
  for h in hs:
   tr=[k for k in B if k!=h] if source else B;y=Z[h][2];p0=pred(tr,h,0,3);p1=pred(tr,h,1,30);raw.append((h,np.mean((y-p0)**2),np.mean((y-p1)**2)));y,p0,p1=scale(y,p0,p1,0,hi);out+=pack(np.repeat(h,len(y)),y,p0,p1,100)
  return out,raw
 a,ra=build(B,True);b,rb=build(C,False);print('BOF raw target MSE',rb,flush=True);return a,b,dict(response='CO2 at conditional H1 30 s',scale=[0,hi],source='4 B heats, OOF proxy center',target='6 C heats',raw_target_mse=rb)

def zenodo():
 z=zipfile.ZipFile(next(ROOT.glob('Zenodo*.zip')));sets=[]
 for name in sorted(n for n in z.namelist() if 'RAW_' in n):
  f=loadmat(io.BytesIO(z.read(name)));X=np.stack([v.ravel() for k,v in f.items() if 'DATA' in k for v in v.ravel()]);Y=np.stack([v.ravel() for k,v in f.items() if 'PROP' in k for v in v.ravel()]);sets.append((X,Y))
 U=np.unique(sets[0][1],axis=0);assert np.array_equal(U,np.unique(sets[1][1],axis=0));mapping={tuple(v):i for i,v in enumerate(U)};p=np.random.default_rng(20261207).permutation(len(U));tr,ca,te=p[:181],p[181:242],p[242:];assert len(set(tr)&set(te))==0
 def features(X):
  v=np.log1p(X);coarse=np.column_stack([a.mean(1) for a in np.array_split(v,8,axis=1)]);fine=np.column_stack([a.mean(1) for a in np.array_split(v,64,axis=1)]);return coarse,np.c_[coarse,fine]
 X,Y=sets[0];ids=np.array([mapping[tuple(y)] for y in Y]);ix=np.isin(ids,tr);lo,hi=Y[ix,2].min(),Y[ix,2].max();models=[make_pipeline(StandardScaler(),Ridge(alpha=30)).fit(v[ix],Y[ix,2]) for v in features(X)]
 def build(k,group):
  X,Y=sets[k];ids=np.array([mapping[tuple(y)] for y in Y]);ix=np.isin(ids,group);v=features(X[ix]);return pack(ids[ix],*scale(Y[ix,2],models[0].predict(v[0]),models[1].predict(v[1]),lo,hi),10)
 return build(0,ca),build(1,te),dict(response='third condition property (no asserted physical unit)',scale=[lo,hi],source='181 training + 61 calibration conditions SET1',target='61 disjoint held-out conditions SET2; all 10 replicates')

def hall():
 d=pd.read_csv(next(ROOT.glob('Indoor*.csv')));d=d[d.experiment_number>0].copy();d['day']=d.Date.str[:10];d['id']=d.day+'|'+d.scenario_label+'|'+d.experiment_number.astype(str);d=d.sort_values(['Date','Sensor_ID']);tr=d.day<='2023-07-11';te=~tr;cols=['Temperature_Room','Humidity_Room','CO2_Room','H2_Room','PM_Total_Room','VOC_Room_RAW'];X=d[cols].to_numpy(float);X[:,2:]=np.log1p(np.maximum(0,X[:,2:]));y=d.CO_Room.to_numpy(float);assert np.isfinite(X).all() and np.isfinite(y).all();hi=np.quantile(y[tr],.99);lo=0.;ids=d.id.to_numpy();models=[make_pipeline(StandardScaler(),Ridge(alpha=100)).fit(X[tr,:k],y[tr]) for k in (3,6)];p0,p1=[m.predict(X[:,:k]) for m,k in zip(models,(3,6))]
 # source reference computed out of day: not independent samples, only a fixed centering device
 for day in d.day[tr].unique():
  v=(d.day==day).to_numpy();fit=tr.to_numpy()&~v
  for k,pp in [(3,p0),(6,p1)]:pp[v]=make_pipeline(StandardScaler(),Ridge(alpha=100)).fit(X[fit,:k],y[fit]).predict(X[v,:k])
 return pack(ids[tr],*scale(y[tr],p0[tr],p1[tr],lo,hi),100),pack(ids[te],*scale(y[te],p0[te],p1[te],lo,hi),100),dict(response='contemporaneous CO_Room proxy, not fire classification',scale=[lo,hi],source='July 10–11, nonbackground',target='July 12–13, day/scenario/experiment groups, not proven independent events')

