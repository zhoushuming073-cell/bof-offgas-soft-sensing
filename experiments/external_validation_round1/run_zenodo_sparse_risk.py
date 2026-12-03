#!/usr/bin/env python3
"""Sparse-label partial-identification test on the Zenodo flame spectra data."""
from pathlib import Path
import zipfile,tempfile
import numpy as np,pandas as pd
from scipy.io import loadmat
from sklearn.cross_decomposition import PLSRegression
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parent; ZIP=ROOT/'Zenodo 火焰光谱数据集.zip'
OUT=ROOT/'results';OUT.mkdir(exist_ok=True);TARGETS=['CH4_pct','CO2_pct','phi'];SEED=20261203

def load_sets():
 with tempfile.TemporaryDirectory() as td:
  with zipfile.ZipFile(ZIP) as zf: zf.extractall(td)
  p=next(Path(td).rglob('ALLSPECTRA_RAW_SET1.mat')).parent
  def get(fn,dk,yk,wk):
   d=loadmat(p/fn);x=np.vstack([np.asarray(v).reshape(-1) for v in d[dk].ravel()]).astype(float);y=np.vstack([np.asarray(v).reshape(-1) for v in d[yk].ravel()]).astype(float);w=np.asarray(d[wk]).reshape(-1);return x,y,w
  return get('ALLSPECTRA_RAW_SET1.mat','new_DATA','new_PROP','WAVE'),get('ALLSPECTRA_RAW_SET2_VAL.mat','new_DATA_SET2','new_PROP_SET2','WAVE_SET2')
def group_means(y,pred,g):
 ids=np.unique(g);return np.vstack([y[g==i].mean(0) for i in ids]),np.vstack([pred[g==i].mean(0) for i in ids])
def interval(b,f,y,L,U,obs):
 obs=np.asarray(obs,bool);miss=~obs;n=len(y);dobs=(f[obs]-y[obs])**2-(b[obs]-y[obs])**2
 dL=(f[miss]-L)**2-(b[miss]-L)**2;dU=(f[miss]-U)**2-(b[miss]-U)**2
 lo=(dobs.sum()+np.minimum(dL,dU).sum())/n;hi=(dobs.sum()+np.maximum(dL,dU).sum())/n
 return float(lo),float(hi),float(np.mean((f-y)**2-(b-y)**2))

def main():
 with threadpool_limits(limits=1):
  (X1,Y1,w1),(X2,Y2,w2)=load_sets();g1=np.unique(Y1,axis=0,return_inverse=True)[1];g2=np.unique(Y2,axis=0,return_inverse=True)[1]
  X1s=(X1-X1.mean(axis=1,keepdims=True))/(X1.std(axis=1,keepdims=True)+1e-9);X2s=(X2-X2.mean(axis=1,keepdims=True))/(X2.std(axis=1,keepdims=True)+1e-9)
  raw=PLSRegression(n_components=40,scale=True,max_iter=1000,tol=1e-6).fit(X1,Y1);snv=PLSRegression(n_components=20,scale=True,max_iter=1000,tol=1e-6).fit(X1s,Y1)
  yt,b=group_means(Y2,raw.predict(X2),g2);_,f=group_means(Y2,snv.predict(X2s),g2)
  rows=[];oracle=[];rng=np.random.default_rng(SEED)
  for j,name in enumerate(TARGETS):
   L=float(Y1[:,j].min());U=float(Y1[:,j].max());bb=np.clip(b[:,j],L,U);ff=np.clip(f[:,j],L,U);yy=yt[:,j];n=len(yy);dis=np.abs(ff-bb)
   d=(ff-yy)**2-(bb-yy)**2;dL=(ff-L)**2-(bb-L)**2;dU=(ff-U)**2-(bb-U)**2;upper=np.maximum(dL,dU);lower=np.minimum(dL,dU);gains=np.sort(upper-d)[::-1]
   kmin=0 if upper.mean()<0 else min(n,int(np.searchsorted(np.cumsum(gains),upper.sum(),side='right')+1))
   oracle.append({'target':name,'n_conditions':n,'label_bound_L':L,'label_bound_U':U,'true_mean_excess_loss_SNV_minus_raw':float(d.mean()),'initial_lower_bound':float(lower.mean()),'initial_upper_bound':float(upper.mean()),'hindsight_oracle_min_labels_for_negative_certificate':kmin,'hindsight_oracle_fraction':kmin/n})
   for frac in [.05,.10,.20,.30,.50]:
    k=max(1,int(round(frac*n)));top=np.zeros(n,bool);top[np.argsort(dis)[-k:]]=True;per=np.zeros(n,bool);per[np.unique(np.floor(np.arange(k)*n/k).astype(int))]=True
    for sch,obs in [('top_disagreement',top),('evenly_spaced',per)]:
     lo,hi,tr=interval(bb,ff,yy,L,U,obs);rows.append({'target':name,'label_fraction':frac,'n_labels':k,'sampling':sch,'interval_lower':lo,'interval_upper':hi,'interval_width':hi-lo,'true_mean_excess_loss':tr,'contains_true_risk':lo<=tr<=hi,'sign_certified':hi<0 or lo>0,'replicates':1})
    rand=[]
    for _ in range(1000):
     obs=np.zeros(n,bool);obs[rng.choice(n,size=k,replace=False)]=True;lo,hi,tr=interval(bb,ff,yy,L,U,obs);rand.append((hi-lo,lo<=tr<=hi,hi<0 or lo>0))
    a=np.asarray(rand,float);rows.append({'target':name,'label_fraction':frac,'n_labels':k,'sampling':'random_1000','interval_lower':np.nan,'interval_upper':np.nan,'interval_width':float(a[:,0].mean()),'true_mean_excess_loss':float(d.mean()),'contains_true_risk':bool(np.mean(a[:,1])==1),'sign_certified':float(a[:,2].mean()),'replicates':1000})
  pd.DataFrame(rows).to_csv(OUT/'zenodo_sparse_risk_intervals.csv',index=False);pd.DataFrame(oracle).to_csv(OUT/'zenodo_sparse_risk_oracle_budget.csv',index=False)
  print(pd.DataFrame(oracle).to_string(index=False))
if __name__=='__main__':main()