"""Optional LP search; proof verification (recovery.py) does not use SciPy.

At the package root with SciPy 1.17.0 and enough memory for the full
23,037 by 1,428 relaxation: python -B search_recovery.py my_certificate.json.
A different optimizer can produce different valid primal and dual arrays.
Do not replace a released certificate just to compare objective values.
"""
from argparse import ArgumentParser
from pathlib import Path
from math import comb
import json
import numpy as np
from recovery import H,K,load_costs,matrix,structure,unrestricted,PAPER


def candidate(costs,p,y):
    levels,sizes,C,T,D,price=structure(costs)
    S=10**12
    a=[max(0,round(S*float(t)/d)) for t,d in zip(p,D)]
    b=[max(0,round(S*float(t))) for t in y]
    assert len(a)==len(C) and len(b)==len(T)
    assert max(D)*max(sum(a),sum(b))<2**63
    # Restore exact feasibility by adding an equal weight to every draw.
    Z=sum(x*d for x,d in zip(a,D))
    W=max(int((matrix(sizes,C,T[i:i+256])@a).max()) for i in range(0,len(T),256))
    slack=comb(len(costs),K)-5*comb(len(costs)-H,K)
    assert slack>0
    add=max(0,-((Z-5*W)//slack))
    return dict(levels=list(levels),sizes=list(sizes),dual_divisor=S,
                per_subset=[[i,t+add] for i,t in enumerate(a) if t+add],
                dual=[[j,t] for j,t in enumerate(b) if t],
                uniform_weight_added=add)


def bounded_candidate(costs,p,y):
    """Restore rounded feasibility with a strict hard-cap witness, not uniform draws."""
    levels,sizes,C,T,D,price=structure(costs)
    hard=json.loads((PAPER/'hard_game.json').read_text(encoding='utf8'))
    assert hard['levels']==list(levels) and hard['sizes']==list(sizes)
    repair=dict(hard['573']['per_subset'])
    # A tiny nonnegative multiple of the strict-feasible law absorbs rounding.
    a=[max(0,round(10**14*float(t)/d)) for t,d in zip(p,D)]
    extra=[round(repair.get(j,0)/10**4) for j in range(len(C))]
    M=matrix(sizes,C,T)
    violation=int(5*max(M@a))-sum(x*d for x,d in zip(a,D))
    slack=sum(x*d for x,d in zip(extra,D))-int(5*max(M@extra))
    assert slack>0
    multiple=min(100,slack//max(1,violation))
    assert multiple>0
    a=[multiple*x+z for x,z in zip(a,extra)]
    b=[max(0,round(10**12*float(t))) for t in y]
    return dict(levels=list(levels),sizes=list(sizes),dual_divisor=10**12,
                per_subset=[[i,t] for i,t in enumerate(a) if t],
                dual=[[j,t] for j,t in enumerate(b) if t],
                hard_cap=573,primary_multiplier=multiple)


def solve(costs,limited=False):
    from scipy.optimize import linprog
    _,sizes,C,T,D,price=structure(costs)
    A=np.empty((len(T),len(C)),dtype=np.float64)
    for i in range(0,len(T),256):
        A[i:i+256]=matrix(sizes,C,T[i:i+256])/np.array(D)
    good=np.array(price)<=(573 if limited else max(price))
    res=linprog(np.array(price)[good],A_ub=A[:,good],b_ub=np.full(len(T),.2),A_eq=np.ones((1,int(sum(good)))),
                b_eq=[1],method='highs-ipm')
    if not res.success:
        raise RuntimeError(res.message)
    x=np.zeros(len(C))
    x[good]=res.x
    return (bounded_candidate if limited else candidate)(costs,x,-res.ineqlin.marginals)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--limited',action='store_true',help='restrict all draws to 573 records')
    opts=p.parse_args()
    costs=load_costs()
    cert=solve(costs,opts.limited)
    verified,_=unrestricted(costs,cert,573 if opts.limited else None)
    with opts.output.open('x',encoding='utf8') as f:
        f.write(json.dumps(cert,separators=(',',':'))+'\n')
    print(json.dumps(verified,default=str,indent=2))
