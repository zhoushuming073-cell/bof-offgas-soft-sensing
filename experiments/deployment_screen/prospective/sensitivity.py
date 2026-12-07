from pathlib import Path
import numpy as np,pandas as pd
from sklearn.metrics import roc_auc_score
root=Path(__file__).resolve().parent
x=pd.read_csv(root/'evaluated_scores.csv');p=pd.read_csv(root.parent/'pairs.csv');keys='direction valid train prep gas kind'.split();x=x.merge(p[keys+['rbT']],on=keys,validate='one_to_one');assert (x.rbT>0).all();x=x[x.DS>0];rows=[]
for key,g in x.groupby(['direction','kind','gas']):
 g=g.sort_values(keys).reset_index(drop=True);harm=g.DT<0;rel=g.DT/g.rbT
 for name in ['raw','normalized']:
  n=int((g[name]>0).sum())
  for method,score in [('candidate',g[name]),('source_rank',g.DS),('energy_rank',-g.energy_ratio)]:
   ix=score.sort_values(ascending=False,kind='stable').index[:n];accepted=g.index.isin(ix);auc=roc_auc_score(harm,-score) if harm.nunique()>1 else np.nan
   rows.append([*key,name,method,len(g),n,int((accepted&harm).sum()),float(np.where(accepted,rel,0).mean()),auc])
s=pd.DataFrame(rows,columns='direction kind gas candidate method eligible accepted harmful mean_relative_gain auc'.split());s.to_csv(root/'matched_coverage.csv',index=False);print(s.to_string(index=False));print(s.groupby(['candidate','method'])[['accepted','harmful']].sum())
