"""Paired, two-output extension on the historical BOF target moments.

Use the *same* two labeled heats for each separate rank-one fit. No newly
acquired or raw furnace records. Small-panel proof checks use all relative
orders; the direct replay uses 58-digit polynomial comparisons and checks
the production optimizer independently. Run at the package root.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import csv
import json
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from independent_panel import Unit, pair, D, EPS
from study import columns, draws, optimum, decisions, caps, strict_breaches


def reference(n,k,h,b1=1,b2=1):
    # The event that either individual count reaches h is stated only at b=1.
    either=2*comb(n-h,k)-comb(max(0,n-2*h),k)
    rank=b1+b2
    distinct=comb(n,k) if rank>k else sum(comb(h+j-1,j)*comb(n-h-j,k-j)
                                           for j in range(rank))
    return either,distinct


def ordered_masks(order, draw):
    """Omitted prefixes immediately before each successive sampled rank."""
    prefix=0
    out=[]
    for i in order:
        if draw>>i&1: out.append(prefix)
        else: prefix |= 1<<i
    return out


def geometry(order,draw):
    """Q=1, all P, residual 8^j/(4*8^n). Express twice each action in scaled units."""
    units={i:8**j for j,i in enumerate(order)}
    observed=sorted(v for i,v in units.items() if draw>>i&1)
    assert 3*max(observed)<4*8**len(order)
    # Largest regret is the larger endpoint distance squared, minimised at the midpoint.
    fit2=min(observed)+max(observed)
    target=ordered_masks(order,draw)
    for tol,gamma in ((0,2),(3,3)):
        for rank,v in enumerate(observed):
            x2=min(fit2,2*gamma*v)
            breached=sum(1<<i for i,t in units.items() if not (draw>>i&1)
                         and x2*(x2-4*t)>4*tol*t*t)
            assert breached==target[rank]


def exhaustive(max_n=7):
    cases=Counter()
    for n in range(2,max_n+1):
        I=tuple(range(n))
        for k in range(1,n):
            N=comb(n,k)
            samples=[sum(1<<i for i in C) for C in combinations(I,k)]
            left=[ordered_masks(I,c) for c in samples]
            for c in samples:
                geometry(I,c)
                geometry(I[::-1],c)
                cases['geometric_draws']+=2
            expected=[[reference(n,k,h,a+1,b+1)[1] for h in range(1,n-k+1)]
                      for a in range(k) for b in range(k)]
            maximum=[reference(n,k,h)[0] for h in range(1,n-k+1)]
            for order in permutations(I):
                rows=[[0]*(n-k+1) for _ in range(k*k)]
                cnt=[0]*(n-k+1)
                for draw,first in zip(samples,left):
                    second=ordered_masks(order,draw)
                    cnt[max(first[0].bit_count(),second[0].bit_count())]+=1
                    for a,l in enumerate(first):
                        for b,r in enumerate(second):
                            rows[a*k+b][(l|r).bit_count()]+=1
                reverse=(order==I[::-1])
                for freq,truth in zip(rows+[cnt],expected+[maximum]):
                    tail=N
                    for z,num in zip(freq,truth):
                        tail-=z
                        assert tail<=num and (not reverse or tail==num)
                        cases['relative_order_tail_cells']+=1
                    if reverse: cases['attained_profiles']+=1
                cases['relative_orders_by_sample_size']+=1
    return dict(cases)


def measure(rows):
    c=D('.01')
    units=[Unit(t) for t in rows]
    out=[]
    B,A,Q=columns(rows)
    cal,held=draws(len(rows),2,False)
    mm,pooled,adv=optimum(A,Q,cal)
    s=caps(B,A,Q,.01)
    actions=decisions(mm,pooled,adv,s,cal)['rank1']
    for i,C in enumerate(combinations(range(len(rows)),2)):
        assert C==tuple(cal[i])
        x=min(pair(*(units[j] for j in C))[1],*(units[j].root(c) for j in C))
        J={j for j,u in enumerate(units) if j not in C and -u.g(x)>c*u.B+EPS}
        assert abs(float(x)-actions[i])<1e-12
        assert J==set(held[i][strict_breaches(actions[i],s[held[i]])])
        out.append(J)
    return out



def oracle(n,d,h):
    """Actual adverse totals held fixed; identities and orders are unknown.

    For positive tolerance and rank one each all-adverse sample is off.
    Otherwise the sharp witness breaches the entire omitted prefix. Enumerate
    both signs independently and all relative orders of the second gas. The
    labels here are anonymous cap positions, NOT names from the measured table.
    """
    def bitset(I):
        return sum(1<<i for i in I)
    I=tuple(range(n))
    draws=[bitset(x) for x in combinations(I,2)]
    def scenarios(order,D_count):
        omitted=[ordered_masks(order,c)[0] for c in draws]
        for J in combinations(I,D_count):
            adverse=bitset(J)
            yield [0 if c&adverse==c else v for c,v in zip(draws,omitted)]
    upper1,upper2=reference(n,2,h)
    extrema=[0,0]
    left=list(scenarios(I,d[0]))
    for ordering in permutations(I):
        for b in scenarios(ordering,d[1]):
            for a in left:
                either=sum(max(x.bit_count(),y.bit_count())>=h for x,y in zip(a,b))
                distinct=sum((x|y).bit_count()>=h for x,y in zip(a,b))
                extrema[0]=max(extrema[0],either)
                extrema[1]=max(extrema[1],distinct)
    assert extrema[0]<=upper1 and extrema[1]<=upper2
    if max(d)<=h+1:
        assert extrema[0]==upper1
    return extrema


def replay():
    with (ROOT/'inputs'/'historical.csv').open(encoding='utf8') as f:
        rows=list(csv.DictReader(f))
    result={}
    for transfer in ('BC','CB'):
        group=[[r for r in rows if r['panel']==transfer+'_'+gas and r['domain']=='T']
               for gas in ('CO','CO2')]
        key=lambda G:[(r['unit'],r['n']) for r in G]
        assert key(group[0])==key(group[1])
        n=len(group[0])
        assert n=={'BC':6,'CB':4}[transfer]
        counts=[sum(float(r['A'])<=0 for r in g) for g in group]
        a,b=map(measure,group)
        N=comb(n,2)
        assert len(a)==len(b)==N
        profile=[]
        for h in range(1,n-1):
            gas1=sum(len(j)>=h for j in a)
            gas2=sum(len(j)>=h for j in b)
            either=sum(max(len(x),len(y))>=h for x,y in zip(a,b))
            distinct=sum(len(x|y)>=h for x,y in zip(a,b))
            upper1,upper2=reference(n,2,h)
            assert max(gas1,gas2)<=either<=distinct<=upper2<=N and either<=upper1
            known_either,known_distinct=oracle(n,counts,h)
            assert either<=known_either and distinct<=known_distinct
            profile.append(dict(h=h,CO=gas1,CO2=gas2,either=either,distinct=distinct,
                                upper_single=comb(n-h,2),upper_either=upper1,upper_distinct=upper2,
                                known_d_sufficient_condition_met=max(counts)<=h+1,
                                known_d_upper_either=known_either,known_d_upper_distinct=known_distinct))
        assert sum(t['CO'] for t in profile)=={'BC':16,'CB':3}[transfer]
        assert sum(t['CO2'] for t in profile)=={'BC':10,'CB':3}[transfer]
        result[transfer]=dict(n=n,k=2,c='.01',d=counts,draws=N,profile=profile)
    return result


def inverse():
    # Planning illustration only; not a power calculation or a heat acquisition.
    out={}
    for n in [4,6,10,15,24,30,50]:
        candidates=[k for k in range(1,n) if 5*reference(n,k,1)[1]<=comb(n,k)]
        if not candidates:
            out[n]=None
            continue
        k=min(candidates)
        r=F(reference(n,k,1)[1],comb(n,k))
        assert r==1-F(comb(k,2),comb(n,2))
        out[n]=dict(k=k,omitted=n-k,risk=str(r))
    return out


if __name__=='__main__':
    if not __debug__: raise RuntimeError('No -O')
    print(json.dumps(dict(checks=exhaustive(),observed=replay(),planning=inverse()),indent=2))
