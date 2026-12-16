#!/usr/bin/env python3
"""Independent Decimal replay of the two complete k=4 empirical tail profiles."""
from tables_audit import source, read
from independent_panel import D,pair
from collections import Counter
from itertools import combinations
from math import comb
import sys,json
from pathlib import Path

def audit(root):
    base=root/'results'
    tables=source(root)
    bounds={(r['panel'],r['map'],r['information'],int(r['h'])):int(r['numerator'])
            for r in read(base/'tails.csv') if r['metric']=='tail' and r['tolerance']=='positive'}
    supplied={(r['panel'],r['map'],int(r['h'])):r for r in read(base/'empirical_tails.csv')}
    stats=Counter()
    for name,U in tables.items():
        if len(U)<10: continue
        n=len(U)
        caps=[u.root(D('.01')) for u in U]
        P={(i,j):pair(U[i],U[j]) for i,j in combinations(range(n),2)}
        hist=Counter()
        for sub in combinations(range(n),4):
            a=sum(U[i].A<=0 for i in sub)
            mm=max(P[s] for s in combinations(sub,2))[1]
            ceilings=sorted(caps[i] for i in sub)
            for rule,x in (('1111',min(mm,ceilings[0])),('1112',min(mm,ceilings[int(a==3)]))):
                count=sum(-u.g(x)>D('.01')*u.B+D('1e-40') for i,u in enumerate(U) if i not in sub)
                hist[rule,count]+=1
                stats['subset_decisions']+=1
        for rule in ('1111','1112'):
            for h in range(1,n-3):
                v=supplied.pop((name,rule,h))
                r=sum(hist[rule,j] for j in range(h,n-3))
                assert r==int(v['empirical']) and int(v['draws'])==comb(n,4)
                for t in ('oracle_d','unknown_d'):
                    assert r<=bounds[name,rule,t,h]==int(v[t])
                if name=='london_5to3_NO2': assert r==int(v['oracle_d'])
                stats['empirical_tails']+=1
    assert not supplied
    return dict(stats)

if __name__=='__main__':
    print(json.dumps(audit(Path(sys.argv[1])),indent=2))

