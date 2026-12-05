import numpy as np, csv
from pathlib import Path
src=Path(__file__).with_name('stage7_finite_sample.py')
ns={'__name__':'stage7_fine_grid'}
exec(compile(src.read_text().replace('1-EPS,181)','1-EPS,361)'),str(src),'exec'),ns)
prev=np.load(src.with_name('stage7_paths.npz'))
rng=np.random.default_rng(20261206);res=[]
for name,p0 in ns['SCENARIOS']:
 p=np.array(p0);s=(rng.random((200,3,4000))<p[None,:,None]).astype(np.int8);u=rng.random((200,4000))
 if name not in ('moderate_safe','favourable_shift','adverse_but_safe'):continue
 for m,peak in [('mix_dynamic',0),('peak_dynamic',1)]:
  st,sg=ns['run'](s[:100],u[:100],peak,1,4000,50)
  old=prev[name+'__'+m];oldn=old[0,:100,1];oldsg=old[1,:100,1]
  row=[name,m,int((oldsg!=0).sum()),int((sg[:,1]!=0).sum()),float(oldn.mean()),float(st[:,1].mean())];res.append(row);print(row,flush=True)
with open(src.with_name('stage7_grid_sensitivity.csv'),'w') as f:
 w=csv.writer(f);w.writerow(['scenario','method','coarse_certified','fine_certified','coarse_cost','fine_cost']);w.writerows(res)
