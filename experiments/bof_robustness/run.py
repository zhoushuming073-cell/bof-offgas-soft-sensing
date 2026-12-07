import os
for x in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[x]='1'
import json, hashlib, platform
from pathlib import Path
from itertools import combinations, permutations
import numpy as np,pandas as pd,scipy,sklearn
from scipy.linalg import solve
from sklearn.preprocessing import StandardScaler
import archive_reader as ar
OUT=Path(__file__).parent
PREPS=['raw','grid','SNV','MSC','SG']; GASES=['CO2','CO']
D=ar.load(); B=tuple(sorted(h for h in D if h.startswith('6B'))); C=tuple(sorted(h for h in D if h.startswith('6C')))
cols='direction k train model prep gas heat domain rb rf D A Q'.split()
def score(b,f,y):
 e=y-b; h=f-b; rb=(e**2).mean(0);rf=((y-f)**2).mean(0);A=(e*h).mean(0);Q=(h*h).mean(0);d=rb-rf; assert np.max(abs(d-2*A+Q))<1e-8
 return np.array([rb,rf,d,A,Q]).T

def idx(S):
 m=min(len(D[h]['I']) for h in S);return {h:D[h]['I'][np.linspace(0,len(D[h]['I'])-1,m,dtype=int)] for h in S}
def full():
 rows=[]
 for direction,S,T in [('BC',B,C),('CB',C,B)]:
  I=idx(S);print(direction,'m',len(I[S[0]]),flush=True)
  for k in range(2,len(S)):
   for tr in combinations(S,k):
    V=tuple(h for h in S if h not in tr);panel=V+T
    stack=lambda d:np.vstack([d[h][I[h]] for h in tr]);y=stack({h:D[h]['Y'] for h in S});P={h:D[h]['P'] for h in S+T};ref=stack({h:D[h]['grid'] for h in S}).mean(0)
    Z={h:dict(raw=D[h]['raw'],**ar.transform(D[h]['grid'],ref)) for h in S+T}
    for model in ['ridge','pls']:
     bm=ar.learner(model,stack(P),y); bs={h:np.clip(bm.predict(P[h]),0,100) for h in panel}
     for prep in PREPS:
      X={h:np.c_[P[h],Z[h][prep]] for h in S+T};fm=ar.learner(model,stack(X),y)
      for h in panel:
       vals=score(bs[h],np.clip(fm.predict(X[h]),0,100),D[h]['Y'])
       for gas,v in zip(GASES,vals):rows.append([direction,k,'|'.join(tr),model,prep,gas,h,'S' if h in V else 'T',*v])
   print('full',direction,k,flush=True)
 pd.DataFrame(rows,columns=cols).to_csv(OUT/'full_units.csv.gz',index=False,compression={'method':'gzip','mtime':0})

def controlled():
 rows=[]; I=idx(C)
 for a,v in permutations(C,2):
  pool=tuple(h for h in C if h not in (a,v));panel=(v,)+B; allh=pool+panel
  P={h:D[h]['P'] for h in C+B}; bm=ar.learner('ridge',P[a][I[a]],D[a]['Y'][I[a]]);g={h:bm.predict(P[h]) for h in allh};e={h:D[h]['Y']-g[h] for h in pool}
  px=StandardScaler().fit(P[a][I[a]]);X={h:np.c_[np.ones(len(P[h])),px.transform(P[h])] for h in allh}; ref=D[a]['grid'][I[a]].mean(0)
  spec={h:dict(raw=D[h]['raw'],**ar.transform(D[h]['grid'],ref)) for h in C+B}
  for prep in PREPS:
   sc=StandardScaler().fit(spec[a][prep][I[a]]);z={h:sc.transform(spec[h][prep]) for h in allh};Z={h:np.c_[np.ones(len(z[h])),z[h]] for h in allh};XZ={h:np.c_[X[h],z[h]] for h in allh};maps={'X':X,'Z':Z,'XZ':XZ}
   moments={}
   for name,features in maps.items():
    moments[name]={h:(features[h][I[h]].T@features[h][I[h]]/len(I[h]),features[h][I[h]].T@e[h][I[h]]/len(I[h])) for h in pool}
   Mbar=np.mean([moments['Z'][h][0] for h in pool],axis=0)
   for tr in combinations(pool,2):
    pred={'g':g}
    for name in ['X','Z','XZ','Zcommon']:
     key='Z' if name=='Zcommon' else name; M,V=map(lambda t:np.mean(t,axis=0),zip(*[moments[key][h] for h in tr]));M=Mbar if name=='Zcommon' else M
     beta=solve(M+.3*np.eye(len(M)),V,assume_a='pos');pred[name]={h:g[h]+maps[key][h]@beta for h in panel}
    for clipping in ['none','clip']:
     for contrast,b,f in [('X_vs_XZ','X','XZ'),('g_vs_Z','g','Z'),('g_vs_X','g','X'),('g_vs_XZ','g','XZ'),('g_vs_Zcommon','g','Zcommon')]:
      for h in panel:
       bb,ff=pred[b][h],pred[f][h]
       if clipping=='clip':bb=np.clip(bb,0,100);ff=np.clip(ff,0,100)
       for gas,s in zip(GASES,score(bb,ff,D[h]['Y'])):rows.append([a,v,'|'.join(tr),prep,gas,clipping,contrast,h,'S' if h==v else 'T',*s])
  print('controlled',a,v,flush=True)
 pd.DataFrame(rows,columns='anchor valid train prep gas clipping contrast heat domain rb rf D A Q'.split()).to_csv(OUT/'controlled_units.csv.gz',index=False,compression={'method':'gzip','mtime':0})
full(); controlled()
(OUT/'manifest.json').write_text(json.dumps(dict(raw_sha256=ar.HASH,protocol='68523cbaedb5dec28e66d8d4f6030d6f1622bfc0',python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.glob('*') if p.is_file() and p.suffix in ['.py','.gz']}),indent=2))
