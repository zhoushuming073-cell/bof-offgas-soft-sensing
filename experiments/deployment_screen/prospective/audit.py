from pathlib import Path
import hashlib,json
import numpy as np,pandas as pd
from sklearn.metrics import roc_auc_score
ROOT=Path(__file__).resolve().parent
PAIR=ROOT.parent/'pairs.csv'
assert hashlib.sha256(PAIR.read_bytes()).hexdigest()=='dc54fa3a191f3a3b8f7ad700a616af5990b13f608d47e0f5cc8ff88bb34aa458'
a=pd.read_csv(PAIR);keys='direction valid train prep gas kind'.split();assert len(a)==1440 and not a.duplicated(keys).any()
# Compute all rules from observable columns only, before joining target outcomes.
obs=a[keys+['DS','AS','QS','QT']].copy();assert np.all(obs.QS>=0) and np.all(obs.QT>=0)
obs['aS']=np.divide(obs.AS,np.sqrt(obs.QS),out=np.zeros(len(obs)),where=obs.QS>0)
obs['source']=obs.DS;obs['raw']=2*obs.AS-obs.QT;obs['normalized']=2*obs.aS*np.sqrt(obs.QT)-obs.QT;obs['reject']=-1.
obs['energy_ratio']=np.divide(obs.QT,obs.QS,out=np.full(len(obs),np.inf),where=obs.QS>0)
obs.to_csv(ROOT/'observable_scores.csv',index=False)
g=obs.merge(a[keys+['DT','AT']],on=keys,validate='one_to_one');g['aT']=np.divide(g.AT,np.sqrt(g.QT),out=np.zeros(len(g)),where=g.QT>0);g.to_csv(ROOT/'evaluated_scores.csv',index=False)
rows=[];bounds=[]
for (direction,kind),h in g.groupby(['direction','kind']):
 h=h[h.DS>0];harm=h.DT<0
 for p in ['source','raw','normalized','reject','energy_ratio']:
  sc=-h[p] if p!='energy_ratio' else h[p];auc=roc_auc_score(harm,sc) if harm.nunique()>1 else np.nan
  acc=h[p]>0 if p!='energy_ratio' else pd.Series(False,index=h.index)
  rows.append([direction,kind,p,len(h),int(harm.sum()),int(acc.sum()) if p!='energy_ratio' else np.nan,int((acc&harm).sum()) if p!='energy_ratio' else np.nan,int((acc&~harm).sum()) if p!='energy_ratio' else np.nan,float(np.where(acc,h.DT,0).mean()) if p!='energy_ratio' else np.nan,auc])
 for p,v in [('raw',h.AT<h.AS-1e-10),('normalized',h.aT<h.aS-1e-10)]:
  bounds.append([direction,kind,p,len(h),int(v.sum()),int((h.DT<h[p]-1e-8).sum())])
s=pd.DataFrame(rows,columns='direction kind policy eligible harmful accepted false_safe retained mean_policy_gain harm_auc'.split());s.to_csv(ROOT/'policy.csv',index=False)
b=pd.DataFrame(bounds,columns='direction kind bound eligible assumption_violation lower_bound_violation'.split());b.to_csv(ROOT/'bounds.csv',index=False)
# Synthetic exact swap verification, independently generate source and target moments.
rng=np.random.default_rng(20261208);err=[]
for trial in range(500):
 p=int(rng.integers(2,17));mats=rng.normal(size=(5,p+5,p));ys=rng.normal(size=(5,p+5));M=np.einsum('jnp,jnq->jpq',mats,mats)/(p+5);v=np.einsum('jnp,jn->jp',mats,ys)/(p+5);lam=10**rng.uniform(-3,1);w=np.array([1/3,1/3,1/3,0,0]);wp=np.array([1/3,1/3,0,1/3,0]);H=lambda w:np.einsum('j,jpq->pq',w,M)+lam*np.eye(p);beta=lambda w:np.linalg.solve(H(w),w@v);b0,b1=beta(w),beta(wp);d=np.linalg.solve(H(wp),(wp-w)@v-np.einsum('j,jpq,q->p',wp-w,M,b0));X=rng.normal(size=(p+5,p));e=rng.normal(size=p+5);Mt=X.T@X/len(e);vt=X.T@e/len(e);gain=lambda b:np.mean(e**2-(e-X@b)**2);diff=2*(vt-Mt@b0)@d-d@Mt@d;err.append([trial,p,lam,np.max(abs(d-(b1-b0))),abs(diff-(gain(b1)-gain(b0)))])
z=pd.DataFrame(err,columns=['trial','p','lambda','coef_error','gain_error']);z.to_csv(ROOT/'synthetic_swaps.csv',index=False);assert z.coef_error.max()<1e-8 and z.gain_error.max()<1e-8
print(s.to_string(index=False));print(b.to_string(index=False));print(z[['coef_error','gain_error']].max())
(ROOT/'manifest.json').write_text(json.dumps({'pairs_sha256':hashlib.sha256(PAIR.read_bytes()).hexdigest(),'protocol_sha256':hashlib.sha256((ROOT/'protocol.md').read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':len(g),'synthetic_swap_checks':len(z),'numpy':np.__version__,'pandas':pd.__version__},indent=2))
