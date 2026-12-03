from pathlib import Path
from functools import lru_cache
from itertools import combinations,permutations
import numpy as np,pandas as pd, json,time,os
from prepare import trailing,lag
R=Path(__file__).resolve().parent/os.environ['CLAIM2_CLOCK']; H=tuple(sorted(p.stem for p in R.glob('6*.npz'))); B=tuple(h for h in H if h.startswith('6B')); C=tuple(h for h in H if h.startswith('6C')); CR=tuple(h for h in C if h!='6C02057'); GRID=np.linspace(0,5000,201); ALPHAS=(.03,.3,3.,30.); STRENGTHS=(.1,.25,.5,1.); GAINS=np.arange(0,1.50001,.1)
D={}
def record(a):
 dt=float(a['dt']);t=np.asarray(a['t']) if 't' in a else np.arange(len(a['O']))*dt;n=lambda s:s
 def trailing(x,s):
  cs=np.concatenate([np.zeros_like(x[:1]),np.cumsum(x,axis=0)]);j=np.arange(1,len(x)+1);k=np.searchsorted(t,t-s,side='right');return (cs[j]-cs[k])/(j-k).reshape((-1,)+(1,)*(x.ndim-1))
 def lag(x,s):return x[np.maximum(0,np.searchsorted(t,t-s,side='right')-1)]
 b=a['b'];c=a['c'];z=b.reshape(-1,8,4).mean(2);c8=c.reshape(-1,8,4).mean(2);x=trailing(z,n(15));sh=x-x.mean(1)[:,None];O=np.maximum.accumulate(np.maximum(a['oh']-a['oh'][0],0));q=a['q'];q60=(O-lag(O,n(60)))/np.maximum(t-lag(t,n(60)),dt)
 S=np.c_[x,sh,sh-sh[0],trailing(c8,n(15)),x-lag(x,n(10)),x-trailing(z,n(60)),trailing(z,n(60)),trailing(z,n(3))-x];bb=trailing(b,n(15));S32=np.c_[bb,trailing(c,n(15)),bb-lag(bb,n(10)),S];p=a['z'];v=trailing(p,n(15));sp=np.c_[v[:,:7]-v[:,:7].mean(1)[:,None],v[:,7:8]-v[0:1,7:8]];Sphys=np.c_[v,sp,sp-sp[0],trailing(a['p'],n(15)),v-lag(v,n(10)),v-trailing(p,n(60)),trailing(p,n(60)),trailing(p,n(3))-v]
 pref=np.r_[x[0].mean(),sh[0].reshape(4,2).mean(1),c[0].mean()];idx=np.flatnonzero(t>=60);sel=np.unique(np.floor(t[idx]),return_index=True)[1];return dict(train_rows=sel,dt=dt,t=t,O=O,q=q,q60=q60,S=S,S32=S32,phys=Sphys,pref=pref,idx=idx,gas=a['gas'],gk=a['gk'],lags=a['lags'])
for h in H:
 with np.load(R/(h+'.npz')) as a:D[h]=record(a)
assert len(H)==10
@lru_cache(None)
def lead(tr,g,setting):return int(np.floor(np.median(np.concatenate([D[h]['lags'][g] for h in tr]))+.5)) if setting=='A' else int(setting)
def features(a,d):
 i=np.searchsorted(a['t'],a['t'][a['idx']]-d,side='right')-1;assert i.min()>=0 and np.all(a['t'][i]<=a['t'][a['idx']]-d+1e-10);t=a['t'][i];O=a['O'][i];q=a['q'][i];u=np.maximum.accumulate(O+1.25*d*O/np.maximum(t,1));p=u/1000;X=np.c_[p,p*p,p*p*p,np.maximum(p[:,None]-np.arange(.5,4,.5),0)**2,q,a['q60'][i],O/np.maximum(t,1),t/100,q*p,a['q60'][i]*p];phase=np.clip(u/3000,0,1.5)[:,None]-.5;S=a['S'][i];P=a['phys'][i];return u,dict(process=X,fusion=np.c_[X,S,S[:,:16]*phase],fusion32=np.c_[X,a['S32'][i],S[:,:16]*phase],fusion_physics=np.c_[X,P,P[:,:16]*phase])
@lru_cache(None)
def feat(h,d):return features(D[h],d)
@lru_cache(None)
def template(h,d,g):
 u=feat(h,d)[0];keep=np.r_[True,np.diff(u)>1e-7];return np.interp(GRID,u[keep],D[h]['gk'][D[h]['idx'],g][keep])
@lru_cache(None)
def priorfit(tr,d,g):
 V=np.stack([template(h,d,g) for h in tr]);mu=V.mean(0);med=np.median(V,0);Z=np.stack([D[h]['pref'] for h in tr]);zm=Z.mean(0);sd=np.maximum(Z.std(0),1e-5);Z=(Z-zm)/sd;sc=max(float(mu.std()),1.);M=np.c_[np.ones(len(mu)),mu/sc];coef=np.linalg.solve(M.T@M/len(mu)+np.eye(2)*.05,M.T@((V-mu)/sc).T/len(mu)).T;coef[:,1]=np.log(np.clip(1+coef[:,1],.25,4));_,_,vt=np.linalg.svd(V-mu,full_matrices=False);phi=vt[:2];scores=(V-mu)@phi.T
 def ridge(Y):
  ym=Y.mean(0);return np.linalg.solve(Z.T@Z+10*np.eye(Z.shape[1]),Z.T@(Y-ym)),ym
 return mu,med,zm,sd,sc,phi,ridge(coef),ridge(scores)
def predictprior(f,a,u):
 mu,med,zm,sd,sc,phi,sim,fp=f;z=np.clip((a['pref']-zm)/sd,-3,3);aa,bb=z@sim[0]+sim[1];return {k:np.interp(u,GRID,v) for k,v in [('mean',mu),('median',med),('sim',aa*sc+np.exp(np.clip(bb,-.7,.7))*mu),('fpcr',mu+(z@fp[0]+fp[1])@phi)]}
@lru_cache(None)
def prior(tr,h,d,g):assert h not in tr;return predictprior(priorfit(tr,d,g),D[h],feat(h,d)[0])
@lru_cache(None)
def fitridge(tr,d,g,mode,base):
 X=[feat(h,d)[1][mode][D[h]['train_rows']] for h in tr];Y=[]
 for h in tr:
  y=D[h]['gas'][D[h]['idx'],g];res=y if base=='direct' else y-prior(tuple(j for j in tr if j!=h),h,d,g)[base];Y.append(res[D[h]['train_rows']])
 mu=np.mean([x.mean(0) for x in X],0);sd=np.maximum(np.sqrt(np.mean([((x-mu)**2).mean(0) for x in X],0)),1e-6);X=[np.c_[np.ones(len(x)),np.clip((x-mu)/sd,-5,5)] for x in X];A=np.stack([x.T@x/len(x) for x in X]);b=np.stack([x.T@y/len(y) for x,y in zip(X,Y)]);reg=np.eye(A.shape[-1]);reg[0,0]=1e-8;co={};ex={}
 for alpha in ALPHAS:
  co[alpha]=np.linalg.solve(A.mean(0)+alpha*reg,b.mean(0));
  if base=='direct' and mode!='fusion32' and mode!='process':ex[alpha]=np.linalg.solve(A+alpha*reg,b[...,None]).squeeze(-1).mean(0)
 return mu,sd,co,ex
def pred_ridge(f,X,base):
 mu,sd,co,ex=f;X=np.c_[np.ones(len(X)),np.clip((X-mu)/sd,-5,5)];o={}
 for a,v in co.items():
  y=X@v
  for s in (1.,) if base is None else STRENGTHS:o[(a,s,'pool')]=y*s+(0 if base is None else base)
  if a in ex:o[(a,1.,'expert')]=X@ex[a]
 return o
def candidates(tr,h,g,setting,record_override=None):
 d=lead(tr,g,setting);a=D[h] if record_override is None else record_override;u,design=feat(h,d) if record_override is None else features(a,d);p=predictprior(priorfit(tr,d,g),a,u);out={'mean':{'mean':p['mean']},'prior':{'fpcr':p['fpcr']},'process':{},'fusion':{},'physics':{}}
 for mode in design:
  group={'fusion32':'fusion','fusion':'fusion','fusion_physics':'physics','process':'process'}[mode]
  for base in ('direct','median') if mode=='process' else ('direct','median','sim','fpcr'):
   vals=pred_ridge(fitridge(tr,d,g,mode,base),design[mode],None if base=='direct' else p[base]);out[group].update({f'{mode}_{base}_{k}':v for k,v in vals.items()})
 return {grp:{k:np.maximum(v,0.) for k,v in vals.items()} for grp,vals in out.items()},d

def r2(y,v):return 1-((v-y)**2).sum(axis=-1)/((y-y.mean())**2).sum()
def fb(v,y,d,t,gain):
 pub=t-d;tick=60+np.floor((pub-60)/5)*5;last=np.searchsorted(t,tick,side='right')-1;last[tick<60]=-1;ok=last>=0;assert np.all(t[last[ok]]<=pub[ok]+1e-10);r=np.zeros_like(v);r[...,ok]=y[last[ok]]-v[...,last[ok]];return np.maximum(0,v+gain*r)
@lru_cache(None)
def select(tr,g,setting):
 sums={};names={}
 for h in tr:
  ps,d=candidates(tuple(j for j in tr if j!=h),h,g,setting);a=D[h];y=a['gas'][a['idx'],g]
  for group,vs in ps.items():
   names[group]=list(vs);v=np.stack(list(vs.values()));s=np.c_[r2(y,v),np.stack([r2(y,fb(v,y,d,a['t'][a['idx']],gain)) for gain in GAINS],1)];sums[group]=sums.get(group,0)+s/len(tr)
 return {group:{0:(names[group][int(np.argmax(s[:,0]))],0.,float(s[:,0].max())),5:(names[group][i],float(GAINS[j]),float(s[i,j+1]))} for group,s in sums.items() for i,j in [np.unravel_index(np.argmax(s[:,1:]),s[:,1:].shape)]}
rows=[];prefix=[]
def evaluate(tr,tests,setting,split,subset):
 for g in range(2):
  chosen=select(tr,g,setting)
  for h in tests:
   assert h not in tr;ps,d=candidates(tr,h,g,setting);a=D[h];y=a['gas'][a['idx'],g]
   for group,picks in chosen.items():
    for step,(name,gain,inner) in picks.items():
     v=ps[group][name];v=fb(v,y,d,a['t'][a['idx']],gain) if step else v;e=y-v;rows.append(dict(setting=setting,subset=subset,split=split,train=';'.join(tr),heat=h,gas=('CO2','CO')[g],step=step,model=group,selected=name,lead=d,gain=gain,inner=inner,r2=r2(y,v),rmse=np.sqrt(np.mean(e**2)),mae=np.mean(abs(e)),n=len(y)))
  # For primary settings, audit prediction on one truncated held-out input (raw preprocessing independently audited).
  if split=='B_to_C' and setting=='A':
   for h in tests:
    a=D[h]
    with np.load(R/(h+'.npz')) as raw:
     for cut in (round(150/a['dt']),len(a['t'])//2,len(a['t'])-1):
      p=record({k:(raw[k][:cut] if k not in ('dt','lags','prefix') else raw[k]) for k in raw.files});full,d=candidates(tr,h,g,setting);small,_=candidates(tr,h,g,setting,p);L=len(p['idx']);y=a['gas'][a['idx'],g];ys=p['gas'][p['idx'],g]
      diff=0.
      for group,picks in chosen.items():
       for step,(name,gain,inner) in picks.items():
        v=full[group][name];w=small[group][name];v=fb(v,y,d,a['t'][a['idx']],gain) if step else v;w=fb(w,ys,d,p['t'][p['idx']],gain) if step else w;diff=max(diff,float(np.max(abs(v[:L]-w))))
      prefix.append(dict(heat=h,gas=g,cut=cut,max_abs_diff=diff));assert diff<1e-10

def permute():
 # Primary historical setting A; exact full stratified group, no feedback / hyperparameter selection.
 Z=np.stack([D[h]['pref'] for h in H]);P=np.array([b+c for b in permutations(range(4)) for c in permutations(range(4,10))]);assert len(P)==17280;out=np.zeros(len(P));means=[];obs=[]
 for i,h in enumerate(H):
  tr=tuple(k for k in H if k!=h);ids=[j for j in range(10) if j!=i];d=lead(tr,0,'A');u=feat(h,d)[0];V=np.stack([template(j,d,0) for j in tr]);mu=V.mean(0);_,_,vt=np.linalg.svd(V-mu,full_matrices=False);phi=vt[:2];Y=(V-mu)@phi.T;Y-=Y.mean(0);m=np.interp(u,GRID,mu);basis=np.stack([np.interp(u,GRID,p) for p in phi]);y=D[h]['gas'][D[h]['idx'],0];means.append(float(r2(y,np.maximum(0,m))))
  for start in range(0,len(P),256):
   pp=P[start:start+256];z=Z[pp[:,ids]];zm=z.mean(1);sd=np.maximum(z.std(1),1e-5);z=(z-zm[:,None,:])/sd[:,None,:];zt=np.clip((Z[pp[:,i]]-zm)/sd,-3,3);coef=np.linalg.solve(z.transpose(0,2,1)@z+10*np.eye(z.shape[-1]),z.transpose(0,2,1)@Y);score=np.einsum('bi,bij->bj',zt,coef);v=np.maximum(0,m+score@basis);out[start:start+len(pp)]+=r2(y,v)/10
 obs=float(out[0]);p=float(np.mean(out>=obs-1e-12));pd.DataFrame({'permutation':[';'.join(map(str,p)) for p in P],'macro_r2':out}).to_csv(R/'permutations.csv',index=False);res=dict(n=len(P),observed=obs,mean_only=float(np.mean(means)),p_exact=p,null_mean=float(np.mean(out)),q95=float(np.quantile(out,.95)),rank=int(np.sum(out>=obs-1e-12)));print('PERM',res,flush=True);(R/'permutation_summary.json').write_text(json.dumps(res,indent=2));return res
if __name__=='__main__':
 print('heats',H,flush=True);print('preprocess prefix checks',sum(len(np.load(R/(h+'.npz'))['prefix']) for h in H),flush=True)
 permute()
 for setting in ('A','30'):
  evaluate(B,C,setting,'B_to_C','all');print(setting,'B_to_C done',flush=True)
  for j,tr in enumerate(combinations(C,4)):
   rem=tuple(h for h in C if h not in tr);evaluate(tr,rem,setting,'C_to_C','all');evaluate(tr,B,setting,'C_to_B','all');print(setting,'combo',j+1,flush=True)
  for h in H:evaluate(tuple(j for j in H if j!=h),(h,),setting,'mixed_LOHO','all')
  pd.DataFrame(rows).to_csv(R/'folds.csv',index=False);pd.DataFrame(prefix).to_csv(R/'prediction_prefix.csv',index=False)
  print('setting done',setting,flush=True)
 f=pd.DataFrame(rows);s=f.groupby(['setting','subset','split','gas','step','model']).agg(macro_r2=('r2','mean'),mean_rmse=('rmse','mean'),worst=('r2','min'),negative=('r2',lambda x:(x<0).sum()),rows=('r2','size')).reset_index();s.to_csv(R/'summary.csv',index=False)
 print(s.query("gas=='CO2' and step==0").to_string(index=False),flush=True)
