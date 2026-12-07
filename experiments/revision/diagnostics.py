"""Post-primary sensitivity; no results used to change the predeclared verdict."""
from dro import *
from pathlib import Path
import json
# Numerical equality witness: choose perturbation attaining triangle bound.
rng=np.random.default_rng(20261202);ea=[];eb=[]
for _ in range(500):
 e=rng.normal(size=30);b=rng.normal(size=7);eps=rng.uniform(.01,2);Delta=-eps*np.outer(e/np.linalg.norm(e),b/np.linalg.norm(b));actual=np.linalg.norm(e-Delta@b)**2;target=(np.linalg.norm(e)+eps*np.linalg.norm(b))**2;ea.append(abs(actual-target));delta=-np.sign(e.mean())*eps*b/np.linalg.norm(b);actual=np.mean((e-delta@b)**2);target=np.mean((e-e.mean())**2)+(abs(e.mean())+eps*np.linalg.norm(b))**2;eb.append(abs(actual-target))
# Diagnostic forced radii; use the source-chosen ridge alpha from the primary run.
f=pd.read_csv(R/'dro_folds.csv');rows=[];qa=[]
for setting in ('A','30'):
 for g in range(2):
  gas=('CO2','CO')[g];d=old.lead(B,g,setting);a=float(f[(f.setting==setting)&(f.split=='B_to_C')&(f.gas==gas)&(f.model=='ridge')].alpha.iloc[0])
  for h in C:
   y=arr(h,d,g)[-1];_,p,s,_=arr(h,d,g);mu,sd,k,*_=design(B,d,g);x=np.c_[np.ones(len(p)),np.clip((np.c_[p,s]-mu)/sd,-5,5)];basev=base(B,h,d,g)
   for kind in ('A','B'):
    for eps in (0.,.1,.3,1.,3.,10.):
     w=coef(B,d,g,kind,a,eps*dist(B,h));v=np.maximum(0,basev+x@w);rows.append(dict(setting=setting,gas=gas,heat=h,kind=kind,alpha=a,eps=eps,r2=old.r2(y,v),spec_norm=np.linalg.norm(w[k:])))
   # Selected models prefix reexecution, recomputing target design on truncated causal arrays.
   with np.load(Path(old.R)/(h+'.npz')) as z:
    for cut in (round(150/D[h]['dt']),len(D[h]['t'])//2,len(D[h]['t'])-1):
     p2=old.record({key:(z[key][:cut] if key not in ('dt','lags','prefix') else z[key]) for key in z.files});u,dd=old.features(p2,d);p=dd['process'];s=np.c_[dd['fusion'][:,p.shape[1]:],np.tile(p2['pref'],(len(p),1))];x2=np.c_[np.ones(len(p)),np.clip((np.c_[p,s]-mu)/sd,-5,5)];b2=np.maximum(0,np.interp(u,G,np.mean([old.template(j,d,g) for j in B],0)));mx=0.
     for kind in ('A','B','ridge','proc'):
      row=f[(f.setting==setting)&(f.split=='B_to_C')&(f.heat==h)&(f.gas==gas)&(f.model==kind)].iloc[0];w=coef(B,d,g,kind,float(row.alpha),float(row.epsilon)*dist(B,h));full=np.maximum(0,basev+x@w);short=np.maximum(0,b2+x2@w);mx=max(mx,float(np.max(abs(full[:len(short)]-short))))
     assert mx<1e-10;qa.append(dict(setting=setting,gas=gas,heat=h,cut=cut,max_error=mx))
pd.DataFrame(rows).to_csv(R/'forced_radius.csv',index=False);pd.DataFrame(qa).to_csv(R/'dro_prefix.csv',index=False);out={'witness_trials_per_form':500,'A_max_error':max(ea),'B_max_error':max(eb),'prefix_checks':len(qa),'prefix_max_error':max(r['max_error'] for r in qa)};(R/'math_audit.json').write_text(json.dumps(out,indent=2));print(out)
