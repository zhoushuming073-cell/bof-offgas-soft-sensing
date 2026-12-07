"""Descriptive diagnostics only. Overlapping fits are not independent observations."""
from pathlib import Path
import pandas as pd
import numpy as np
import hashlib, json, platform, scipy, sklearn
R=Path(__file__).resolve().parent
p=pd.read_csv(R/'sensitivity_pairs.csv'); g=pd.read_csv(R/'sensitivity_groups.csv'); u=pd.read_csv(R/'sensitivity_units.csv.gz')
assert len(p)==6880 and len(g)==1280 and len(u)==35680 and (g.n==g.expected).all()
assert not u.duplicated('direction valid k train scheme model prep gas domain unit'.split()).any()
assert np.max(abs(u.D-2*u.A+u.Q))<1e-9
r=p[(p.DS>0)&(p.DT<0)].copy(); r['mechanism']=np.where(r.AT<=0,'nonpositive_alignment','excess_amplitude');r['half_rescue']=r.halfT>0
assert not r.loc[r.AT<=0,'half_rescue'].any()
agg=g.groupby(['direction','k','scheme']).agg(groups=('n','size'),pairs=('n','sum'),positive=('source_positive','sum'),reverse=('reversals','sum'),retained=('retained','sum'),switch=('switch','sum')).reset_index()
agg.to_csv(R/'size_summary.csv',index=False)
r.groupby(['direction','scheme','mechanism']).agg(n=('DT','size'),half_rescue=('half_rescue','sum')).reset_index().to_csv(R/'mechanism_summary.csv',index=False)
a=g[g.scheme=='all'].merge(g[g.scheme=='equal'],on='direction valid k model prep gas'.split(),suffixes=('_a','_e'))
a['both']=a.switch_a&a.switch_e;a['all_only']=a.switch_a&~a.switch_e;a['equal_only']=~a.switch_a&a.switch_e
a.groupby(['direction','k'])[['both','all_only','equal_only']].sum().reset_index().to_csv(R/'switch_overlap.csv',index=False)
rows=[]
for key,w in p.groupby('direction scheme valid model prep gas'.split()):
    sets={frozenset(t.split('|')):(k,ds,dt) for t,k,ds,dt in zip(w.train,w.k,w.DS,w.DT)}
    for t,(k,ds,dt) in sets.items():
        for s,(k2,ds2,dt2) in sets.items():
            if len(s)==len(t)+1 and t<s and ds>0 and ds2>0:
                rows.append([*key,k,'|'.join(sorted(t)),'|'.join(sorted(s)),dt,dt2])
x=pd.DataFrame(rows,columns='direction scheme valid model prep gas k before_train after_train before after'.split());x['bad_to_good']=(x.before<0)&(x.after>0);x['good_to_bad']=(x.before>0)&(x.after<0);x['diff']=x.after-x.before
x.to_csv(R/'nested_edges.csv',index=False)
x.groupby(['direction','scheme','k']).agg(n=('diff','size'),bad_to_good=('bad_to_good','sum'),good_to_bad=('good_to_bad','sum'),med_change=('diff','median')).reset_index().to_csv(R/'nested_summary.csv',index=False)
lo=p[((p.direction=='BC')&(p.k==3)|(p.direction=='CB')&(p.k==5))&(p.scheme=='all')].groupby(['direction','model','prep','gas'])[['DS','DT']].mean().reset_index()
lo.to_csv(R/'loho_check.csv',index=False)
files=['run.py','continue_sensitivity.py','analyze_sensitivity.py','primary_units.csv','sensitivity_units.csv.gz','sensitivity_pairs.csv','sensitivity_groups.csv','size_summary.csv','mechanism_summary.csv','switch_overlap.csv','nested_edges.csv','nested_summary.csv','loho_check.csv']
(R/'sensitivity_manifest.json').write_text(json.dumps(dict(protocol='f788a070ea539ab1d7ec9238df2a921157f706c1',archive_sha256='cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727',cache='reused prior reconstructed causal feature caches; original archive hash verified; fresh directory required for raw rebuild',python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,sha256={f:hashlib.sha256((R/f).read_bytes()).hexdigest() for f in files if (R/f).is_file()}),indent=2)+'\n')
