"""Sharp hard cap on the Air workload proxy; verify integer game witnesses.

python -B hard_budget.py                       # check released witnesses
python -B hard_budget.py --search new.json     # optional SciPy LP search
python -B hard_budget.py --certificate new.json # check alternate witnesses
"""
import json
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import numpy as np

from recovery import (ALPHA, H, K, PAPER, empirical, load_costs, matrix, structure,
                      support_vector, ensure)


def game(costs, certificate):
    """A draw distribution gives an upper bound, an adversarial one a lower."""
    levels,sizes,C,T,D,price = structure(costs)
    ensure(certificate['levels']==list(levels) and certificate['sizes']==list(sizes),
           'mask mismatch')
    out={}
    dist={}
    calendar=list(combinations(range(len(costs)),K))
    burden=[sum(costs[i] for i in draw) for draw in calendar]
    lookup={v:i for i,v in enumerate(levels)}

    def kind(draw):
        counts=[0]*len(levels)
        for i in draw:
            counts[lookup[costs[i]]]+=1
        return tuple(counts)

    kinds=[kind(draw) for draw in calendar]
    for lim in (572,573):
        trial=certificate[str(lim)]
        a=support_vector(trial['per_subset'],len(C))
        b=support_vector(trial['adversary'],len(T))
        ensure(min(sum(a),sum(b))>0 and max(D)*max(sum(a),sum(b))<2**63,
               'bad mass or int64 capacity')
        ensure(all(w<=lim or not x for w,x in zip(price,a)), 'ineligible subset')
        Z=sum(v*x for v,x in zip(D,a))
        R=sum(b)
        dual=np.zeros(len(C),dtype=np.int64)
        worst=0
        for start in range(0,len(T),256):
            block=T[start:start+256]
            M=matrix(sizes,C,block)
            worst=max(worst,int(np.max(M@np.array(a,dtype=np.int64))))
            dual+=np.array(b[start:start+len(block)],dtype=np.int64)@M
        # Conditional on a draw's type s, the chance a random bad set misses it
        # is sum_t (b_t / R) M_ts / D_s. Randomize uniformly within each t.
        lower=min(F(int(v),R*d) for v,d,w in zip(dual,D,price) if w<=lim)
        upper=F(worst,Z)
        ensure(0<=upper-lower<F(1,10**7), 'weak game certificate')
        ensure((ALPHA<lower if lim==572 else upper<=ALPHA), 'threshold unsupported')
        out[str(lim)]=dict(upper=upper,lower=lower,gap=upper-lower,
                           draw_support=sum(d for d,x in zip(D,a) if x),
                           positive_draw_types=sum(x>0 for x in a),Z=Z,
                           positive_adversary_types=sum(x>0 for x in b),R=R)
        if lim==573:
            by_type={tuple(map(int,row)):F(v,Z) for row,v in zip(C,a)}
            dist['573']=[by_type[t] for t in kinds]
    out['minimum_hard_cap']=573
    out['feasible_design']=empirical(dist,burden)['573']
    ensure(out['feasible_design']['max_rows']==573, 'cap not attained')
    return out


def pack(costs,solutions):
    levels,sizes,C,T,D,price=structure(costs)
    cert=dict(levels=list(levels),sizes=list(sizes))
    def sparse(v):
        return [[i,t] for i,t in enumerate(v) if t]
    for lim,(p,y) in solutions.items():
        S=10**12
        a=[max(0,round(S*float(x)/d)) for x,d in zip(p,D)]
        b=[max(0,round(S*float(x))) for x in y]
        cert[str(lim)]=dict(per_subset=sparse(a),adversary=sparse(b))
    return cert


def search(costs):
    """Locate a crossover by solving adjacent games. Search not required for proof."""
    from scipy.optimize import linprog
    levels,sizes,C,T,D,price=structure(costs)
    A=matrix(sizes,C,T)/np.array(D)
    solutions={}
    for lim in (572,573):
        good=np.array(price)<=lim
        pay=np.column_stack([A[:,good],-np.ones(len(T))])
        objective=[0]*int(good.sum())+[1]
        res=linprog(objective,A_ub=pay,b_ub=np.zeros(len(T)),
                    A_eq=[[1]*int(good.sum())+[0]],b_eq=[1],method='highs-ipm')
        ensure(res.success,res.message)
        p=np.zeros(len(C))
        p[good]=res.x[:-1]
        solutions[lim]=(p,-res.ineqlin.marginals)
    return pack(costs,solutions)


def main():
    p=ArgumentParser(description=__doc__)
    x=p.add_mutually_exclusive_group()
    x.add_argument('--search',type=Path)
    x.add_argument('--certificate',type=Path)
    opt=p.parse_args()
    w=load_costs()
    if opt.search:
        cert=search(w)
    else:
        cert=json.loads((opt.certificate or PAPER/'hard_game.json').read_text(encoding='utf8'))
    out=game(w,cert)
    if opt.search:
        with opt.search.open('x',encoding='utf8') as f:
            f.write(json.dumps(cert,separators=(',',':'))+'\n')
    elif not opt.certificate:
        expected=json.loads((PAPER/'hard_summary.json').read_text(encoding='utf8'))
        ensure(json.loads(json.dumps(out,default=str))==expected,'changed hard budget')
    print(json.dumps(out,indent=2,default=str))


if __name__=='__main__': main()
