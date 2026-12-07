"""Replay the locked full grid, optionally seeding from verified primary_units.csv."""
import run, hashlib, sys, itertools, zipfile, multiprocessing as mp, math
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import pandas as pd, numpy as np
ROOT=Path(__file__).resolve().parent
KEY='direction valid k train scheme'.split()
COLS='direction valid k train scheme model prep gas domain unit ntrain n rb rf D A Q half'.split()
def read_rows():
    primary=ROOT/'primary_units.csv'; ck=ROOT/'sensitivity_checkpoint.csv'
    parts=[]
    if primary.exists():
        assert hashlib.sha256(primary.read_bytes()).hexdigest()=='daee0e483d6df1c715fdcb29d315d01c4965db7dde7d84460ea35cb4b43988fa'
        parts.append(pd.read_csv(primary))
    if ck.exists(): parts.append(pd.read_csv(ck))
    d=pd.concat(parts,ignore_index=True) if parts else pd.DataFrame(columns=COLS)
    if len(d):
        assert not d.duplicated(KEY+['model','prep','gas','domain','unit']).any()
        sizes=d.groupby(KEY).size().reset_index(name='rows')
        assert (sizes.rows==sizes.direction.map({'BC':140,'CB':100})).all(), 'Incomplete task; repair the checkpoint before resuming.'
    return d

def main():
    archive=Path(sys.argv[1]); assert hashlib.file_digest(archive.open('rb'),'sha256').hexdigest()=='cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727'
    with zipfile.ZipFile(archive) as z: names=sorted(n for n in z.namelist() if n.endswith('.xlsb'))
    run.DATA=dict(run.load_one((archive,n)) for n in names)
    assert len(run.DATA)==10 and sum(len(v[1]) for v in run.DATA.values())==12449
    B=tuple(sorted(h for h in run.DATA if h.startswith('6B'))); C=tuple(sorted(h for h in run.DATA if h.startswith('6C')))
    d=read_rows(); ck=ROOT/'sensitivity_checkpoint.csv'
    done=set(map(tuple,d[KEY].drop_duplicates().itertuples(index=False,name=None)))
    tasks=[]
    for direction,S,T in [('BC',B,C),('CB',C,B)]:
        for k in range(2,len(S)):
            for scheme in ['equal','all']:
                for valid in S:
                    for tr in itertools.combinations([h for h in S if h!=valid],k):
                        if (direction,valid,k,'|'.join(tr),scheme) not in done: tasks.append((direction,S,T,valid,tr,scheme))
    if len(sys.argv)>2: tasks=tasks[:int(sys.argv[2])]
    print('selected',len(tasks),flush=True)
    for i,task in enumerate(tasks):
        rows=run.worker(task)
        pd.DataFrame(rows,columns=COLS).to_csv(ck,mode='a',index=False,header=not ck.exists())
        if (i+1)%10==0: print(i+1,'/',len(tasks),flush=True)
    summarize()
def summarize():
    d=read_rows(); assert len(d)>0
    keys=KEY+['model','prep','gas']; assert not d.duplicated(keys+['domain','unit']).any(); assert np.max(abs(d.D-2*d.A+d.Q))<1e-9
    d.to_csv(ROOT/'sensitivity_units.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    v=d.groupby(keys+['domain'])[['rb','rf','D','A','Q','half']].mean().unstack('domain');v.columns=[''.join(t) for t in v.columns];v=v.reset_index();v.to_csv(ROOT/'sensitivity_pairs.csv',index=False)
    rows=[]
    for key,g in v.groupby('direction valid k scheme model prep gas'.split()):
        p=g[g.DS>0]; expected=math.comb(3 if key[0]=='BC' else 5,key[2]); rows.append([*key,len(g),expected,len(p),g.DT.min(),g.DT.max(),p.DT.min(),p.DT.max(),int((p.DT<0).sum()),int((p.DT>0).sum()),bool((p.DT<0).any() and (p.DT>0).any())])
    s=pd.DataFrame(rows,columns='direction valid k scheme model prep gas n expected source_positive minT maxT positive_minT positive_maxT reversals retained switch'.split());s.to_csv(ROOT/'sensitivity_groups.csv',index=False)
    print(s.groupby(['direction','k','scheme']).agg(groups=('n','size'),pairs=('n','sum'),positive=('source_positive','sum'),reverse=('reversals','sum'),retained=('retained','sum'),switch=('switch','sum')).to_string(),flush=True)
    print('units',len(d),'tasks',len(d[KEY].drop_duplicates()),'complete groups',int((s.n==s.expected).sum()),'/',len(s),flush=True)
if __name__=='__main__': main()
