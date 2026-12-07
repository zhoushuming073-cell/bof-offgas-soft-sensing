from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd
from analyze import state
R=Path(__file__).parent
u=pd.read_csv(R/'full_units.csv.gz');out=[]
for (k,model,prep,gas),g in u.query('direction=="CB" and k in [2,3]').groupby(['k','model','prep','gas']):
 S=sorted(g[g.domain=='S'].heat.unique());T=sorted(g[g.domain=='T'].heat.unique())
 for V in combinations(S,2):
  z=g[~g.train.map(lambda s:bool(set(s.split('|'))&set(V)))];tr=sorted(z.train.unique()); sets=[set(t.split('|')) for t in tr];adj=np.array([[len(x-y)==1 for y in sets] for x in sets]);q=z.pivot(index='train',columns='heat',values=['D','rb']).reindex(tr);s=q['D'][list(V)].to_numpy();rs=q['rb'][list(V)].to_numpy();t=q['D'][T].to_numpy();rt=q['rb'][T].to_numpy()
  for m in [0,.01,.05]:
   x=state(s.mean(1),t.mean(1),rs.mean(1),rt.mean(1),adj,m);p=x[1].copy();n=x[2].copy();ok=x[3]
   for j in [None,0,1]:
    si=s.mean(1) if j is None else s[:,j];rsi=rs.mean(1) if j is None else rs[:,j]
    for l in [None,*range(len(T))]:
     ti=t.mean(1) if l is None else np.delete(t,l,axis=1).mean(1);rti=rt.mean(1) if l is None else np.delete(rt,l,axis=1).mean(1);q0=state(si,ti,rsi,rti,adj,m);ok=ok and q0[3];p &= q0[1];n &= q0[2]
   # Strongest witness: both source heats separately positive, every target heat strictly signed.
   e=(s>np.maximum(1e-8,m*rs)).all(1);pp=e & (t>np.maximum(1e-8,m*rt)).all(1);nn=e & (t<-np.maximum(1e-8,m*rt)).all(1)
   out.append(dict(k=k,model=model,prep=prep,gas=gas,valid='|'.join(V),margin=m,G=int(x[3]),joint_loo_G=int(ok),joint_same_endpoints=int(p.any() and n.any()),all_individual_heats=int(pp.any() and nn.any())))
a=pd.DataFrame(out);a.to_csv(R/'joint_source_target.csv',index=False);print(a.groupby(['k','margin'])[['G','joint_loo_G','joint_same_endpoints','all_individual_heats']].sum().to_string())
