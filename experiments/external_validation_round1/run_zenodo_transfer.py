#!/usr/bin/env python3
"""SET1 grouped-CV model selection and SET2 external test for flame spectra."""
from pathlib import Path
import zipfile,tempfile,json
import numpy as np,pandas as pd
from scipy.io import loadmat
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import r2_score,mean_absolute_error,mean_squared_error
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
ZIP=ROOT/'Zenodo 火焰光谱数据集.zip'; TARGETS=['CH4_pct','CO2_pct','phi']

def load_data():
 with tempfile.TemporaryDirectory() as td:
  with zipfile.ZipFile(ZIP) as z: z.extractall(td)
  p=next(Path(td).rglob('ALLSPECTRA_RAW_SET1.mat')).parent
  def rd(fn,xk,yk,wk):
   d=loadmat(p/fn);x=np.vstack([np.asarray(v).reshape(-1) for v in d[xk].ravel()]).astype(float);y=np.vstack([np.asarray(v).reshape(-1) for v in d[yk].ravel()]).astype(float);w=np.asarray(d[wk]).ravel();return x,y,w
  return rd('ALLSPECTRA_RAW_SET1.mat','new_DATA','new_PROP','WAVE'),rd('ALLSPECTRA_RAW_SET2_VAL.mat','new_DATA_SET2','new_PROP_SET2','WAVE_SET2')
def groups(y): return np.unique(y,axis=0,return_inverse=True)[1]
def avg(y,p,g):
 ids=np.unique(g);return np.vstack([y[g==i].mean(0) for i in ids]),np.vstack([p[g==i].mean(0) for i in ids])
def mets(y,p):return {'r2':[float(r2_score(y[:,j],p[:,j])) for j in range(3)],'mae':[float(mean_absolute_error(y[:,j],p[:,j])) for j in range(3)],'rmse':[float(np.sqrt(mean_squared_error(y[:,j],p[:,j]))) for j in range(3)]}
def cv(X,Y,g,nc):
 o=np.zeros_like(Y);cv=GroupKFold(5)
 for tr,te in cv.split(X,Y,g):
  m=PLSRegression(n_components=nc,scale=True,max_iter=1000,tol=1e-6).fit(X[tr],Y[tr]);o[te]=m.predict(X[te])
 yy,pp=avg(Y,o,g);return mets(yy,pp)

def run():
 (X1,Y1,w1),(X2,Y2,w2)=load_data();g1,g2=groups(Y1),groups(Y2)
 if not np.array_equal(np.unique(Y1,axis=0),np.unique(Y2,axis=0)):raise ValueError('Condition grids differ')
 X1s=(X1-X1.mean(1,keepdims=True))/(X1.std(1,keepdims=True)+1e-9);X2s=(X2-X2.mean(1,keepdims=True))/(X2.std(1,keepdims=True)+1e-9)
 records=[]
 for prep,A,grid in [('raw',X1,[5,10,15,20,30,40,50]),('SNV',X1s,[5,10,15,20,30,40])]:
  for nc in grid:
   m=cv(A,Y1,g1,nc);records.append({'preprocessing':prep,'n_components':nc,'mean_r2':float(np.mean(m['r2']),),**{f'r2_{TARGETS[j]}':m['r2'][j] for j in range(3)},**{f'mae_{TARGETS[j]}':m['mae'][j] for j in range(3)}})
 cvdf=pd.DataFrame(records);cvdf.to_csv(OUT/'zenodo_source_group_cv.csv',index=False)
 chosen={p:int(cvdf[cvdf.preprocessing==p].sort_values('mean_r2',ascending=False).iloc[0].n_components) for p in ['raw','SNV']}
 ext=[]
 for prep,A,B in [('raw',X1,X2),('SNV',X1s,X2s)]:
  nc=chosen[prep];m=PLSRegression(n_components=nc,scale=True,max_iter=1000,tol=1e-6).fit(A,Y1);pr=m.predict(B);yy,pp=avg(Y2,pr,g2);mm=mets(yy,pp)
  ext.append({'model':f'PLS_{prep}_{nc}','n_components_selected_on_SET1':nc,'evaluation_unit':'303 condition means; 10 technical replicates averaged',**{f'r2_{TARGETS[j]}':mm['r2'][j] for j in range(3)},**{f'mae_{TARGETS[j]}':mm['mae'][j] for j in range(3)},**{f'rmse_{TARGETS[j]}':mm['rmse'][j] for j in range(3)}})
  print(prep,nc,mm,flush=True)
 pd.DataFrame(ext).to_csv(OUT/'zenodo_external_metrics.csv',index=False)
 u1=np.unique(Y1,axis=0);u2=np.unique(Y2,axis=0)
 X1m=np.vstack([X1[g1==i].mean(0) for i in range(len(u1))]);X2m=np.vstack([X2[g2==i].mean(0) for i in range(len(u2))])
 cos=np.sum(X1m*X2m,1)/(np.linalg.norm(X1m,axis=1)*np.linalg.norm(X2m,axis=1));cor=np.array([np.corrcoef(a,b)[0,1] for a,b in zip(X1m,X2m)]);ratio=X2m.mean(1)/X1m.mean(1)
 pd.DataFrame({'condition_id':np.arange(len(u1)),'cosine_similarity':cos,'pearson_spectral_shape_correlation':cor,'set2_to_set1_mean_intensity_ratio':ratio}).to_csv(OUT/'zenodo_paired_condition_domain_shift.csv',index=False)
 summ={'selected_components_SET1_CV':chosen,'external_metrics':ext,'median_spectral_correlation':float(np.median(cor)),'median_cosine_similarity':float(np.median(cos)),'median_mean_intensity_ratio':float(np.median(ratio)),'overall_mean_intensity_ratio':float(X2m.mean()/X1m.mean()),'n_conditions':len(u1),'replicates_per_condition':10,'SET2_labels_used_for_selection':False}
 (OUT/'zenodo_transfer_summary.json').write_text(json.dumps(summ,indent=2)+'\n')
def main():
 with threadpool_limits(limits=1): run()
if __name__=='__main__':main()