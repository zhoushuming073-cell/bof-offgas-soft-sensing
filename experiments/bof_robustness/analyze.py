from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd
ROOT=Path(__file__).parent
MET=['rb','rf','D','A','Q']
def connected(p,n,eligible,adj):
 seen=set(np.flatnonzero(p));stack=list(seen)
 while stack:
  i=stack.pop()
  for j in np.flatnonzero(adj[i]&eligible):
   if j not in seen:seen.add(j);stack.append(j)
 return any(n[i] for i in seen)
def state(s,t,rs,rt,adj,margin):
 a=max(1e-8,0) # historical strict numerical tolerance
 elig=s>np.maximum(a,margin*rs);p=elig&(t>np.maximum(a,margin*rt));n=elig&(t<-np.maximum(a,margin*rt));G=p.any() and n.any();L=bool(np.any(adj & p[:,None] & n[None,:]));E=G and not L;bar=E and not connected(p,n,elig,adj)
 return elig,p,n,G,L,E,bar

def evaluate(g, V, T, key, rows, comparisons):
 tr=sorted(g.train.unique());trainsets=[set(t.split('|')) for t in tr];adj=np.array([[len(x-y)==1 for y in trainsets] for x in trainsets]);S=g[g.heat.isin(V)].groupby('train')[MET].mean().reindex(tr);tt=g[g.heat.isin(T)].set_index(['train','heat'])[MET];M=np.stack([tt.loc[(t,slice(None)),:].reindex(T,level='heat').to_numpy() for t in tr]);assert M.shape==(len(tr),len(T),5) and np.isfinite(M).all() and np.isfinite(S).all().all(); T0=M.mean(1);s=S.D.to_numpy();rs=S.rb.to_numpy();t=T0[:,2];rt=T0[:,0]
 for margin in [0,.01,.05]:
  elig,p,n,G,L,E,bar=state(s,t,rs,rt,adj,margin); ps=p.copy();ns=n.copy(); looG=looE=looBar=0
  for i in range(len(T)):
   u=np.delete(M,i,axis=1).mean(1);_,pp,nn,gg,ll,ee,bb=state(s,u[:,2],rs,u[:,0],adj,margin);ps&=pp;ns&=nn;looG+=gg;looE+=ee;looBar+=bb
  # Source validation omissions, only meaningful for multi-source panels.
  srcG=srcE=srcBar=0
  if len(V)>1:
   for drop in V:
    q=g[g.heat.isin(set(V)-{drop})].groupby('train')[MET].mean().reindex(tr);_,_,_,gg,ll,ee,bb=state(q.D.to_numpy(),t,q.rb.to_numpy(),rt,adj,margin);srcG+=gg;srcE+=ee;srcBar+=bb
  rows.append(dict(**key,valid='|'.join(V),nV=len(V),nT=len(T),n=len(tr),margin=margin,eligible=int(elig.sum()),positive=int(p.sum()),negative=int(n.sum()),G=int(G),L=int(L),E=int(E),barrier=int(bar),all_target_G=int(G and looG==len(T)),all_target_E=int(E and looE==len(T)),all_target_barrier=int(bar and looBar==len(T)),same_endpoints=int(G and ps.any() and ns.any()),same_endpoints_E=int(E and ps.any() and ns.any() and looE==len(T)),all_source_G=int(G and len(V)>1 and srcG==len(V)),all_source_E=int(E and len(V)>1 and srcE==len(V))))
  if margin==0:
   for i,h in enumerate(tr):comparisons.append(dict(**key,valid='|'.join(V),nV=len(V),train=h,DS=s[i],DT=t[i],rbS=rs[i],rbT=rt[i],AT=T0[i,3],QT=T0[i,4],source_positive=bool(elig[i]),target_positive=bool(p[i]),reversal=bool(n[i]),negative_every_target=bool(n[i] and (M[i,:,2]<-1e-8).all()),negative_every_loo=bool(n[i] and all(np.delete(M[i,:,2],j).mean()<-1e-8 for j in range(len(T)))),positive_every_target=bool(p[i] and (M[i,:,2]>1e-8).all()),alignment_nonpositive=bool(n[i] and T0[i,3]<=0),half_rescue=bool(n[i] and T0[i,3]-.25*T0[i,4]>1e-8)))

def full():
 a=pd.read_csv(ROOT/'full_units.csv.gz'); rows=[];pairs=[];print('raw unit rows',len(a));assert not a.duplicated(['direction','k','train','model','prep','gas','heat']).any()
 for (d,k,model,prep,gas),g in a.groupby(['direction','k','model','prep','gas']):
  S=sorted(g[g.domain=='S'].heat.unique());T=sorted(g[g.domain=='T'].heat.unique())
  for nv in range(1,len(S)-k+1):
   if nv>3:continue
   for V in combinations(S,nv):
    h=g[~g.train.map(lambda x:bool(set(x.split('|'))&set(V)))]; assert h.train.nunique()==__import__('math').comb(len(S)-nv,k)
    if h.train.nunique()<2:continue
    evaluate(h,V,T,dict(direction=d,k=k,model=model,prep=prep,gas=gas),rows,pairs)
 a=pd.DataFrame(rows);p=pd.DataFrame(pairs);a.to_csv(ROOT/'full_groups.csv',index=False);p.to_csv(ROOT/'full_pairs.csv.gz',index=False,compression={'method':'gzip','mtime':0});print('FULL GROUPS');print(a.groupby(['nV','margin'])[['n','eligible','G','L','E','barrier','all_target_G','all_target_E','same_endpoints','same_endpoints_E','all_source_G','all_source_E']].sum().to_string());print('FULL BY DIRECTION MODEL',a.query('nV==1 and margin==0').groupby(['direction','model'])[['n','eligible','G','E','all_target_G','all_target_E','same_endpoints']].sum().to_string());print('FULL MECHANISM');print(p.groupby('nV')[['source_positive','reversal','negative_every_target','negative_every_loo','alignment_nonpositive','half_rescue']].sum().to_string());print('FULL E GROUPS');print(a.query('E==1').to_string(index=False));return a,p

def ctrl():
 a=pd.read_csv(ROOT/'controlled_units.csv.gz');rows=[];pairs=[];print('control unit rows',len(a));assert not a.duplicated(['anchor','valid','train','prep','gas','clipping','contrast','heat']).any()
 for (anchor,v,prep,gas,clip,contrast),g in a.groupby(['anchor','valid','prep','gas','clipping','contrast']):
  evaluate(g,[v],sorted(g[g.domain=='T'].heat.unique()),dict(anchor=anchor,prep=prep,gas=gas,clipping=clip,contrast=contrast),rows,pairs)
 a=pd.DataFrame(rows);p=pd.DataFrame(pairs);a.to_csv(ROOT/'controlled_groups.csv',index=False);p.to_csv(ROOT/'controlled_pairs.csv.gz',index=False,compression={'method':'gzip','mtime':0});print('CTRL GROUPS');print(a.groupby(['clipping','contrast','margin'])[['n','eligible','G','E','barrier','all_target_G','all_target_E','same_endpoints','same_endpoints_E']].sum().to_string());print('CTRL MECHANISM');print(p.groupby(['clipping','contrast'])[['source_positive','reversal','negative_every_target','negative_every_loo','alignment_nonpositive','half_rescue']].sum().to_string());keys=['anchor','valid','train','prep','gas','clipping'];q=p[p.contrast=='g_vs_Z'].merge(p[p.contrast=='g_vs_Zcommon'],on=keys,suffixes=('_actual','_common'));print('common moment comparison');print(q.groupby('clipping').apply(lambda x:pd.Series(dict(n=len(x),source_sign_changed=((x.DS_actual>1e-8)!=(x.DS_common>1e-8)).sum(),target_sign_changed=((x.DT_actual>1e-8)!=(x.DT_common>1e-8)).sum(),both_eligible=(x.source_positive_actual&x.source_positive_common).sum(),reversed_to_retained=(x.reversal_actual&x.target_positive_common).sum(),retained_to_reversed=(x.target_positive_actual&x.reversal_common).sum())),include_groups=False).to_string());return a,p
if __name__=='__main__':
 if (ROOT/'full_units.csv.gz').exists():full()
 if (ROOT/'controlled_units.csv.gz').exists():ctrl()
