import json, hashlib
from pathlib import Path
import numpy as np
from build_pairs import bof,zenodo,hall
from certify import atoms,frontier,min_cost,evaluate,marginal_order,witnesses,fractional_lower
R=Path(__file__).resolve().parent

def run():
    rng=np.random.default_rng(20261207); out={}; gamma=.005
    for name,fn in [('BOF',bof),('Zenodo',zenodo),('Hall',hall)]:
        _,target,meta=fn(); l,u,d,g=atoms(target,name=='Zenodo'); w=u-l; truth=float(d.sum()); data=dict(meta=meta,units=len(d),clusters=len(set(g)),truth=truth,support=[float(l.sum()),float(u.sum())],gamma=gamma,cases=[])
        for a in (0,5,20,100,500):
            lo,cap,ids=witnesses(l,u,g,a,gamma)
            gain=d-l if truth>0 else u-d; need=-l.sum() if truth>0 else u.sum(); oracle=min_cost(frontier(gain,g,a)[0],need)
            base=evaluate(np.argsort(-w,kind='stable'),l,u,d,g,a); marginal=evaluate(marginal_order(w,g,a),l,u,d,g,a)
            order=marginal_order(w,g,a,first=ids)[:len(ids)]
            plan=evaluate(order,l,u,d,g,a)
            # Exact feasible witness traces at 0 and +/-gamma on this prediction geometry.
            L=l.sum(); W=w.sum(); witness_costs={}
            for delta in (-gamma,0.,gamma):
                x=l+(delta-L)/W*w; q=evaluate(order,l,u,x,g,a)
                assert q['sign']==np.sign(delta) and q['cost']<=cap
                witness_costs[str(delta)]=q['cost']
            # Below the fixed-plan optimum, construct two indistinguishable completions.
            short,_=frontier(w,g,a)[1](cap-1); mask=np.zeros(len(w),bool); mask[short]=True
            rem=w[~mask].sum(); ls=l[mask].sum(); us=u[mask].sum(); ls0=l[~mask].sum(); us0=u[~mask].sum(); common=max(ls,gamma-us0)
            assert rem>=gamma-1e-12 and common<=min(us,-ls0)+1e-12
            null=l.copy()
            if w[mask].sum()>0: null[mask]+=w[mask]*(common-ls)/w[mask].sum()
            null[~mask]+=w[~mask]*(-common-ls0)/rem; alt=null.copy(); alt[~mask]+=w[~mask]*gamma/rem
            assert np.all(null>=l-1e-12) and np.all(alt<=u+1e-12) and abs(null.sum())<1e-12 and abs(alt.sum()-gamma)<1e-12 and np.array_equal(null[mask],alt[mask])
            rand=[evaluate(rng.permutation(len(d)),l,u,d,g,a)['cost'] for _ in range(1000)]
            assert oracle<=min(base['cost'],marginal['cost'],plan['cost'],min(rand)) and plan['cost']<=cap
            lp=fractional_lower(l,u,g,a,gamma,rng) if a==20 else None
            row=dict(a=a,oracle=oracle,width=base,marginal=marginal,dp_plan=plan,random_mean=float(np.mean(rand)),random_q05_q95=np.quantile(rand,[.05,.95]).tolist(),uniform_fixed_cap=cap,deterministic_adaptive_lower=max(lo.values()),witness_bounds=lo,witness_plan_costs=witness_costs,below_cap_indistinguishable=True,randomized_lower=lp)
            data['cases'].append(row); print(name,a,truth,oracle,base['cost'],marginal['cost'],plan['cost'],cap,max(lo.values()),lp,flush=True)
        out[name]=data; (R/'results.json').write_text(json.dumps(out,indent=2,default=lambda x:x.item()))
if __name__=='__main__':run()
