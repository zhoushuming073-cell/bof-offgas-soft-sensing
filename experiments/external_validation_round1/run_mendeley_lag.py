#!/usr/bin/env python3
"""Known-delay injection stress test using real Mendeley CO/CO2 sensor traces.
This is a method test only: target delays are artificial, not measured physical lags.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.signal import detrend,lfilter
from scipy.ndimage import gaussian_filter1d
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
CSV=ROOT/'Indoor Fire Dataset with Distributed Multi-Sensor Nodes_Industrial Hall.csv';SEED=20261203

def estimate(a,b,method,maxlag=12):
 if method=='raw_ccf': aa,bb=a-a.mean(),b-b.mean()
 elif method=='linear_detrend_ccf': aa,bb=detrend(a),detrend(b)
 elif method=='first_difference_ccf': aa,bb=np.diff(a),np.diff(b)
 elif method=='ar1_prewhitened_ccf':
  am,bm=a.mean(),b.mean();ac=a-am;phi=np.dot(ac[1:],ac[:-1])/(np.dot(ac[:-1],ac[:-1])+1e-12);phi=float(np.clip(phi,-.95,.95));aa=(a[1:]-am)-phi*(a[:-1]-am);bb=(b[1:]-bm)-phi*(b[:-1]-bm)
 vals=[]
 for k in range(maxlag+1):
  u,v=(aa,bb) if k==0 else (aa[:-k],bb[k:])
  vals.append(-np.inf if len(u)<30 or np.std(u)<1e-8 or np.std(v)<1e-8 else np.corrcoef(u,v)[0,1])
 return int(np.argmax(vals)),float(np.max(vals))
def ar1_noise(n,rng,phi=.6):return lfilter([np.sqrt(1-phi**2)],[1,-phi],rng.normal(size=n))

def main():
 df=pd.read_csv(CSV);df['ts']=pd.to_datetime(df.Date,utc=True);df=df.sort_values(['Sensor_ID','ts'])
 rows=[];rng=np.random.default_rng(SEED);methods=['raw_ccf','linear_detrend_ccf','first_difference_ccf','ar1_prewhitened_ccf']
 for sid,g in df.groupby('Sensor_ID'):
  g=g.sort_values('ts').reset_index(drop=True);segids=(g.ts.diff().dt.total_seconds().fillna(10)>10.5).cumsum()
  for seg,sg in g.groupby(segids):
   if len(sg)<1000:continue
   for sig in ['CO_Room','CO2_Room']:
    raw=sg[sig].to_numpy(float);n0=min(len(raw),600);start=int(rng.integers(0,len(raw)-n0+1));x0=raw[start:start+n0]
    if x0.std()<1e-8:continue
    x=(x0-x0.mean())/x0.std();n=len(x);tt=np.arange(n)
    for k in [1,3,6,9]:
     shifted=np.interp(tt-k,tt,x,left=x[0],right=x[-1])
     for noise_sd in [.3,.6]:
      for common_amp in [0.,1.,5.,10.]:
       rr=np.random.default_rng(SEED+k*1000+int(noise_sd*100)+int(common_amp*10)+int(seg)*13)
       noise=ar1_noise(n,rr,.6)*noise_sd;c=gaussian_filter1d(rr.normal(size=n),sigma=50);c=(c-c.mean())/(c.std()+1e-12)
       y=shifted+noise+common_amp*c;xo=x+common_amp*c
       for method in methods:
        kh,peak=estimate(xo,y,method)
        rows.append({'sensor_id':sid,'segment_id':int(seg),'signal':sig,'n':n,'true_lag_s':k*10,'noise_sd':noise_sd,'common_mode_amp_sd':common_amp,'method':method,'estimated_lag_s':kh*10,'abs_error_s':abs(kh-k)*10,'peak_correlation':peak})
 trials=pd.DataFrame(rows);trials.to_csv(OUT/'mendeley_known_lag_trials.csv',index=False)
 summ=(trials.groupby(['method','common_mode_amp_sd']).agg(n=('abs_error_s','size'),mae_lag_error_s=('abs_error_s','mean'),median_abs_error_s=('abs_error_s','median'),exact_rate=('abs_error_s',lambda x:float(np.mean(x==0))),within_10s_rate=('abs_error_s',lambda x:float(np.mean(x<=10))),mean_peak_corr=('peak_correlation','mean')).reset_index())
 summ.to_csv(OUT/'mendeley_known_lag_summary.csv',index=False)
 print(summ.to_string(index=False))
if __name__=='__main__':main()