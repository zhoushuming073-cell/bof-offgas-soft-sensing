from run import *
from itertools import combinations
@lru_cache(None)
def coord(h,d,kind):
 a=D[h];idx=a['idx'];i=idx-round(d/a['dt']);assert np.all(a['t'][i]<=a['t'][idx]-d+1e-10)
 if kind=='spline_dose':return feat(h,d)[0],GRID
 if kind=='raw_dose':
  with np.load(R/(h+'.npz')) as r:O=r['O'][i]-r['O'][0]
  return np.maximum.accumulate(O+1.25*d*O/np.maximum(a['t'][i],1)),GRID
 if kind=='elapsed_time':return a['t'][idx],np.linspace(0,1000,201)
 raise ValueError(kind)
@lru_cache(None)
def vprior(tr,h,d,g,kind):
 assert h not in tr;u,G=coord(h,d,kind);V=[]
 for j in tr:
  v,_=coord(j,d,kind);keep=np.r_[True,np.diff(v)>1e-7];V.append(np.interp(G,v[keep],D[j]['gk'][D[j]['idx'],g][keep]))
 return np.maximum(0,np.interp(u,G,np.mean(V,0)))
rows=[]
for setting in ['A','10','20','30','45']:
 for subset in ['all','regular']:
  C0=C if subset=='all' else CR
  splits=[('B_to_C',B,C0)]+[(split,tr,test) for tr in combinations(C0,4) for split,test in [('C_to_C',tuple(h for h in C0 if h not in tr)),('C_to_B',B)]]
  if subset=='all':splits += [('mixed_LOHO',tuple(j for j in H if j!=h),(h,)) for h in H]
  for split,tr,tests in splits:
   for g in range(2):
    d=lead(tr,g,setting)
    for kind in ['spline_dose','raw_dose','elapsed_time']:
     sc=[]
     for j in tr:
      sub=tuple(k for k in tr if k!=j);di=lead(sub,g,setting);v=vprior(sub,j,di,g,kind);a=D[j];y=a['gas'][a['idx'],g];sc.append([r2(y,fb(v,y,di,a['dt'],gain)) for gain in GAINS])
     gain=float(GAINS[np.argmax(np.mean(sc,0))])
     for h in tests:
      a=D[h];y=a['gas'][a['idx'],g];v=vprior(tr,h,d,g,kind)
      for step in [0,5]:
       vv=fb(v,y,d,a['dt'],gain) if step else v
       rows.append(dict(setting=setting,subset=subset,split=split,train=';'.join(tr),heat=h,gas=('CO2','CO')[g],kind=kind,step=step,r2=r2(y,vv),rmse=np.sqrt(np.mean((y-vv)**2))))
f=pd.DataFrame(rows);f.to_csv(R/'clock_control_folds.csv',index=False);s=f.groupby(['setting','subset','split','gas','step','kind']).r2.agg(['mean','min','count']).reset_index();s.to_csv(R/'clock_control_summary.csv',index=False);print(s.query("gas=='CO2' and step==0 and setting in ['A','30']").to_string(index=False))
