"""Rebuild archived audit inputs from the raw workbooks and causal cache."""
import sys
sys.path[:0]=['experiments/falsification','scripts']
from revision_bof import load,r,OUT
import common_h1 as old
import numpy as np,pandas as pd

def main(path):
    raw=load(path);bundle={}
    for h,(x,w,o) in raw.items():
        z,c=old.extract_physics_spectral(x,w)
        with np.load('data/cache/'+h+'.npz') as a:
            assert np.max(a['prefix'])<1e-10
            bundle[h]=dict(dt=float(a['dt']),O=o,bands=a['b'],contrast=a['c'],gas=a['gas'],q=a['q'],
                           O_fit=a['oh'],gas_k2=a['gk'],raw_x=x,wl=w,z_phys=z,c_phys=c)
    rows=[]
    for fn,tag in [(old.make_fixed_lead_fn(30),'fixed'),(old.make_train_median_lead_fn('baseline/archived_results/q2_lag_windows_h1.csv'),'median')]:
        rows+=old.run_truncated_prefix_checks(bundle,fn,r.H,True,experiment_tag=tag)
    a=pd.DataFrame(rows);a.to_csv(OUT/'legacy_prefix.csv',index=False)
    print(len(a),a.max_abs_diff.max())
if __name__=='__main__':main(sys.argv[1])
