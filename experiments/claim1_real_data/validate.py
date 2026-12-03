from pathlib import Path
import numpy as np,pandas as pd,json,hashlib
from scipy.interpolate import BSpline
from scipy.optimize import lsq_linear
from scipy.signal import savgol_filter,csd,coherence
from numpy.lib.stride_tricks import sliding_window_view as sw
from scipy.stats import t as tdist
import statsmodels.api as sm
R=Path(__file__).resolve().parent
H=['6B03205','6B03206','6B03270','6B03271','6C02057','6C02058','6C02059','6C02060','6C02107','6C02108']; P=dict(zip(H,[(20,1),(5,10),(10,10),(5,10),(10,10),(5,10),(10,1),(20,.1),(10,100),(5,100)])); G=['CO2','CO'];SEED=20261202
SC=[('H2_R711',711,20261128,'random'),('H2_R740',740,20261129,'random'),('H2_R763',763,20261130,'random'),('H2_C740',740,20261131,'cluster')]
def axis(n,dur,seed,mode):
 rng=np.random.default_rng(seed); total=round(dur*2)+1
 if mode=='random': idx=np.r_[0,np.sort(rng.choice(np.arange(1,total-1),n-2,replace=False)),total-1]
 else:
  gaps=np.ones(n-1,int); rem=total-n
  while rem:
   j=int(rng.integers(n-1));a=min(rem,int(rng.integers(2,5)));gaps[j]+=a;rem-=a
  idx=np.r_[0,np.cumsum(gaps)]
 return idx*.5

def fit(O,t,s,p):
 k=np.r_[[0.]*4,np.arange(s,t[-1],s),[t[-1]]*4]; b=BSpline(k,np.eye(len(k)-4),3); A=b.antiderivative()(t)-b.antiderivative()(0.); D=np.diff(np.eye(A.shape[1]),n=2,axis=0);w=np.ones(len(O));y=O-O[0]
 for _ in range(2):
  f=lsq_linear(np.vstack([A*np.sqrt(w)[:,None],np.sqrt(p)*D]),np.r_[y*np.sqrt(w),np.zeros(len(D))],bounds=(0,np.inf),max_iter=120);c=f.x;res=y-A@c;z=res-np.median(res);scale=max(1.4826*np.median(abs(z)),.1);w=np.minimum(1,1.345*scale/np.maximum(abs(z),1e-9))
 return b(t)@c,bool(f.success)
def detr(x,s):
 k=max(3,round(s/2));k+=1-k%2;return x-pd.Series(x).rolling(k,center=True,min_periods=1).mean().to_numpy()
def unit(x):
 x=x-x.mean(axis=-1,keepdims=True);return x/np.maximum(np.linalg.norm(x,axis=-1,keepdims=True),1e-12)
def build():
 out={}; qa=[]
 for h in H:
  a=np.load(R/f'{h}.npz'); O=a['O']; gas=a['gas']; spec=a['spec']; variants=[('H0',np.arange(len(O))*.5)]
  if h==H[4]:variants += [('H1',np.arange(len(O))*1.)]+[(s,axis(len(O),dur,seed,mode)) for s,dur,seed,mode in SC]
  for name,t in variants:
   sp,pe=P[h] if not(h==H[4] and name=='H0') else (5,1);q,ok=fit(O,t,sp,pe);qa.append(dict(heat=h,clock=name,fit_success=ok,qmin=q.min(),duration=t[-1]))
   dt=np.median(np.diff(t)); n=int((t[-1]+dt)//2); dat=pd.DataFrame(dict(b=(t//2).astype(int),q=q,CO2=gas[:,0],CO=gas[:,1],spec=spec,dose=(O-O[0])/(O[-1]-O[0]))).groupby('b').mean().reindex(range(n))
   # For H2 only, fill empty two-second bins by linear interpolation for offline sensitivity; not observed timestamps.
   gaps=int(dat.q.isna().sum());dat=dat.interpolate(limit_direction='both');qa[-1]['empty_bins_interpolated']=gaps
   out[h,name]=dat
 pd.DataFrame(qa).to_csv(R/'fit_audit.csv',index=False);return out

def windows(d,clock='nine',roll=60,w=180,maxlag=90,absolute=False,source='q',stage=False):
 W=w//2;L=maxlag//2;C=45;rows=[]; series={}
 for h in H:
  if clock=='nine' and h==H[4]:continue
  x=d[h,clock if h==H[4] and clock!='nine' else 'H0'];q=x.q.to_numpy(); signal=detr(x[source].to_numpy(),roll); ys={g:detr(x[g].to_numpy(),roll) for g in G};series[h]=(signal,ys)
  if stage:
   # Independent all complete nonoverlapping windows within contiguous flow regimes; threshold 3.5, not archived E1 segmentation.
   regime=(q>=3.5).astype(int); edges=np.r_[0,np.where(np.diff(regime)!=0)[0]+1,len(q)]; starts=[(i,regime[a]) for a,b in zip(edges[:-1],edges[1:]) for i in range(a,min(b,len(q)-C)-W+1,W)]
  else: starts=[(i,-1) for i in range(0,len(q)-W-C+1,W//2)]
  for i,group in starts:
   if np.std(signal[i:i+W])<1e-6:continue
   rows.append((h,i,W,float(np.median(q[i:i+W])),unit(signal[i:i+W]),L,float(x.dose.iloc[i:i+W].median()),group))
 return rows,series

def estimate(rows,ys,ab=False):
 # vectorize by heat and cache all candidate windows once per heat
 out=np.empty((len(rows),2));
 for h in dict.fromkeys(r[0] for r in rows):
  ids=[i for i,r in enumerate(rows) if r[0]==h]; W=rows[ids[0]][2];L=rows[ids[0]][5]; v=unit(sw(ys[h],W));idx=np.array([rows[i][1] for i in ids]); x=np.stack([rows[i][4] for i in ids]); corr=np.einsum('ijk,ik->ij',v[idx[:,None]+np.arange(L+1)],x); k=np.argmax(abs(corr) if ab else corr,axis=1);out[ids]=np.c_[2*k,corr[np.arange(len(ids)),k]]
 return out

def stats(rows,z,stage=False):
 q=np.array([r[3] for r in rows]);hs=np.array([r[0] for r in rows]); a,b=np.quantile(q,[1/3,2/3]); gr=np.array([r[7] for r in rows]) if stage else np.where(q<=a,0,np.where(q<=b,1,2)); high=1 if stage else 2; dif=[];low=[];hi=[]
 for h in sorted(set(hs)):
  x=z[(hs==h)&(gr==0),0];y=z[(hs==h)&(gr==high),0]
  if len(x) and len(y):low.append(np.median(x));hi.append(np.median(y));dif.append(np.median(x)-np.median(y))
 med=[np.median(z[gr==g,0]) if np.any(gr==g) else np.nan for g in range(high+1)];return dict(n=len(rows),low=float(med[0]),mid=float(med[1]) if not stage else None,high=float(med[-1]),matched=len(dif),matched_diff=float(np.median(dif)) if dif else None,matched_positive=int(np.sum(np.array(dif)>0)),diff=float(med[0]-med[-1]),nonincreasing=bool(np.all(np.diff(med)<=0)),boundary=float(np.mean((z[:,0]==0)|(z[:,0]==rows[0][5]*2))),median_peak=float(np.median(z[:,1])),paired_low=float(np.median(low)) if low else None,paired_high=float(np.median(hi)) if hi else None)

def main():
 d=build();summary=[];details=[];reg=[];freq=[];main=None
 configs=[('main','nine',60,180,90,False),('w120','nine',60,120,90,False),('w240','nine',60,240,90,False),('roll30','nine',30,180,90,False),('roll120','nine',120,180,90,False),('lag30','nine',60,180,30,False),('lag60','nine',60,180,60,False),('absolute','nine',60,180,90,True),('H0','H0',60,180,90,False),('H1','H1',60,180,90,False)]+[(name,name,60,180,90,False) for name,*_ in SC]
 for tag,clock,roll,w,L,ab in configs:
  rows,s=windows(d,clock,roll,w,L,ab)
  for g in G:
   ys={h:y[g] for h,(x,y) in s.items()};z=estimate(rows,ys,ab);summary.append(dict(config=tag,gas=g,**stats(rows,z)))
   for r,v in zip(rows,z):details.append(dict(config=tag,gas=g,heat=r[0],start=2*r[1],flow=r[3],progress=r[6],lag=v[0],peak=v[1]))
  if tag=='main':main=(rows,s)
 # Independent regression on 120 s windows with 60 s step, fixed effects + linear progress, cluster t df H-1.
 for clock in ['nine','H1']+[n for n,*_ in SC]:
  rows,s=windows(d,clock,60,120,90)
  for g in G:
   z=estimate(rows,{h:y[g] for h,(x,y) in s.items()});f=pd.DataFrame({'heat':[r[0] for r in rows],'flow':[r[3] for r in rows],'progress':[r[6] for r in rows],'lag':z[:,0]});f['flow_z']=f.groupby('heat').flow.transform(lambda x:(x-x.mean())/x.std(ddof=0));f['progress_c']=f.progress-f.groupby('heat').progress.transform('mean'); X=pd.concat([f[['flow_z','progress_c']],pd.get_dummies(f.heat,dtype=float)],axis=1);m=sm.OLS(f.lag,X).fit(cov_type='cluster',cov_kwds={'groups':f.heat,'use_correction':True});b=m.params.flow_z;se=m.bse.flow_z;crit=tdist.ppf(.975,f.heat.nunique()-1);reg.append(dict(clock=clock,gas=g,windows=len(f),heats=f.heat.nunique(),beta=b,se=se,lo=b-crit*se,hi=b+crit*se))
 # Frequency diagnostic: phase slope on coherent low-frequency bins; no inference of physical delay.
 for h in H:
  a=d[h,'H1' if h==H[4] else 'H0'];x=detr(a.q.to_numpy(),60)
  for g in G:
   y=detr(a[g].to_numpy(),60);f,C=coherence(x,y,fs=.5,nperseg=64,noverlap=32);_,Pxy=csd(x,y,fs=.5,nperseg=64,noverlap=32); phase=np.unwrap(np.angle(Pxy));sel=(f>=.015)&(f<=.10)&(C>=.5); slope=float(-np.polyfit(f[sel],phase[sel],1)[0]/(2*np.pi)) if sel.sum()>=3 else None;freq.append(dict(heat=h,gas=g,mean_coherence=float(C[(f>=.015)&(f<=.10)].mean()),coherent_bins=int(sel.sum()),phase_slope_s=slope))
 pd.DataFrame(summary).to_csv(R/'lag_summary.csv',index=False);pd.DataFrame(details).to_csv(R/'lag_windows.csv',index=False);pd.DataFrame(reg).to_csv(R/'regression.csv',index=False);pd.DataFrame(freq).to_csv(R/'frequency.csv',index=False)
 print('PRIMARY',pd.DataFrame(summary).query("config in ['main','H1']").to_string(index=False),flush=True);print('REG',pd.DataFrame(reg).to_string(index=False),flush=True);print('FREQ',pd.DataFrame(freq).to_string(index=False),flush=True)
 rng=np.random.default_rng(SEED);rows,s=main;null=[];sim=[];st=[]
 for g in G:
  ys={h:y[g] for h,(x,y) in s.items()};real=stats(rows,estimate(rows,ys));
  for j in range(300):
   zz={h:np.roll(y,int(rng.integers(1,len(y)))) for h,y in ys.items()};v=stats(rows,estimate(rows,zz));null.append(dict(config='main',gas=g,rep=j,**v))
  for snr in [.15,.5,1.]:
   for lag in [10,30,60,80]:
    for j in range(100):
     zz={}
     for h,(x,y) in s.items():
      e=ys[rng.choice([k for k in ys if k!=h])];e=e[np.arange(len(x))%len(e)];e=np.roll(e,int(rng.integers(len(e))));e=(e-e.mean())/max(e.std(),1e-9);dx=np.r_[np.zeros(lag//2),x[:-lag//2]];zz[h]=snr*dx/max(dx.std(),1e-9)+e
     z=estimate(rows,zz);sim.append(dict(gas=g,snr=snr,true=lag,rep=j,mae=np.mean(abs(z[:,0]-lag)),hit6=np.mean(abs(z[:,0]-lag)<=6)))
 for roll in [30,60,120]:
  for w in [40,60]:
   rows,s=windows(d,'nine',roll,w,90,stage=True)
   for g in G:
    ys={h:y[g] for h,(x,y) in s.items()};real=stats(rows,estimate(rows,ys),True);ds=[]
    for j in range(300):
     zz={h:np.roll(y,int(rng.integers(1,len(y)))) for h,y in ys.items()};v=stats(rows,estimate(rows,zz),True);ds.append(v['matched_diff']);null.append(dict(config=f'stage_{roll}_{w}',gas=g,rep=j,**v))
    st.append(dict(roll=roll,window=w,gas=g,**real,conditional_tail=(1+sum(v>=real['matched_diff'] for v in ds))/301))
 df=pd.DataFrame(null);df.to_csv(R/'null_panels.csv',index=False);df=pd.DataFrame(sim);df.to_csv(R/'simulation_panels.csv',index=False);df.groupby(['gas','snr'])[['mae','hit6']].mean().to_csv(R/'simulation_summary.csv');pd.DataFrame(st).to_csv(R/'stage_summary.csv',index=False)
 print('SIM',df.groupby(['gas','snr'])[['mae','hit6']].mean().to_string(),flush=True);print('STAGE',pd.DataFrame(st).to_string(index=False),flush=True);print('counts',len(null),len(sim),flush=True)
if __name__=='__main__':main()
