"""Re-run PEAK using the exact same Gaussian allocation histories as Stage 8.
Retains Stage 7 conservative grid oracle and 50-label stopping looks.
"""
import numpy as np, csv
from pathlib import Path
here=Path(__file__).parent
src=(here/'stage7_finite_sample.py').read_text()
assert src.count('if t%step==0:')==1
ns={'__name__':'stage8_peak_matched'}
exec(compile(src.replace('if t%step==0:','if t>=150 and (t-150)%500==0:'),'stage8_peak_matched','exec'),ns)
W=ns['W'];LO=ns['LO'];HI=ns['HI'];caps=[1000,2000,4000,6000,8000,12000];rows=[];paths={}
for seed,rep in [(20261207,60),(20261208,100)]:
    rng=np.random.default_rng(seed)
    for name,p0 in ns['SCENARIOS']:
        p=np.array(p0);streams=(rng.random((rep,3,12000))<p[None,:,None]).astype(np.int8);coins=rng.random((rep,12000))
        st,sg=ns['run'](streams,coins,1,1,12000,50);st=st[:,1];sg=sg[:,1];paths[str(seed)+'__'+name]=np.stack([st,sg]);delta=W@p-.5;vp=W@np.maximum(LO-p,0);vm=W@np.maximum(p-HI,0);truth=1 if delta>1e-10 and vp<.04-1e-10 else -1 if delta<-1e-10 and vm<.04-1e-10 else 0
        for cap in caps:
            s=np.where(st<=cap,sg,0);cost=np.minimum(st,cap);correct=int(np.sum((s==truth)&(s!=0)));wrong=int(np.sum((s!=truth)&(s!=0)))
            rows.append(dict(scenario=name,design='gaussian',evidence='peak',cap=cap,rep=rep,correct=correct,wrong=wrong,abstain=rep-correct-wrong,mean_cost=cost.mean(),delta=delta,vplus=vp,vminus=vm,seed=seed))
        print(seed,name,rows[-1],flush=True)
        with open(here/'stage8_peak_matched.csv','w') as f:wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
        np.savez_compressed(here/'stage8_peak_matched_paths.npz',**paths)
