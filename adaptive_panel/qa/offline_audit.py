#!/usr/bin/env python3
"""Offline check of all 1,508 performance and 30 activation rows.

From qa: python -B offline_audit.py ..
Only archived moments, published tables and standard-library QA modules are
used; no production implementation or raw measurements are loaded. This
checks the decision calculation, not the original sensor fit. The checker
uses Decimal (58 digits), solves the minimax by active pair lower bounds
and verifies them against every sampled unit. It checks the strict event
directly against quadratic loss and again using a separately calculated cap.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
import json, sys
from independent_panel import ZERO, ONE, D, EPS, pair
from tables_audit import source, read

def grids(name,n):
    levels=(D('0'),D('.01'),D('.05'))
    if name.startswith(('BC_', 'CB_')):
        return [(2,1,levels+(D('1e-8'),),('uniform',))]
    if name.startswith('UCI270_'):
        return [(2,1,levels+(D('.1'),),('uniform','prefix'))]
    if name.startswith('UCI551_'):
        return [(k,1,levels,('prefix',)) for k in (1,2)]
    h=next(h for h in range(1,n-3) if 5*comb(n-h,4)<=comb(n,4))
    return [(4,h,levels,('uniform','prefix'))]

def audit(base):
    if not __debug__: raise RuntimeError('enable assertions (do not pass -O)')
    results=base/'results'
    perf=read(results/'performance.csv')
    rows={(r['panel'],r['design'],int(r['k']),D(r['c']),r['rule']):r for r in perf}
    assert len(rows)==len(perf)==1508
    activation=read(results/'activation.csv')
    act={(r['panel'],int(r['nonpositive'])):r for r in activation}
    assert len(act)==len(activation)==30
    stats,gaps=Counter(),Counter()
    for name,U in source(base).items():
        n=len(U)
        I=range(n)
        pairs={(i,j):pair(U[i],U[j]) for i,j in combinations(I,2)}
        for k,h,levels,designs in grids(name,n):
            for c in levels:
                roots=[u.root(c) for u in U]
                caps_at_risk=sum(-u.g(ONE)>c*u.B+EPS for u in U)
                assert caps_at_risk==sum(r<ONE for r in roots)
                @lru_cache(maxsize=512)
                def losses(x):
                    g=[u.g(x) for u in U]
                    v=[-y>u.B*c+EPS for u,y in zip(U,g)]
                    assert v==[x>r for r in roots],(name,k,c,x)
                    return g,v,[u.opt-y for u,y in zip(U,g)]
                agg=defaultdict(Counter)
                activity=[Counter() for _ in range(k+1)]
                first=tuple(range(k))
                samples=combinations(I,k) if 'uniform' in designs else [first]
                for sub in samples:
                    out=[i for i in I if i not in sub]
                    a=sum(U[i].A<=0 for i in sub)
                    z,mm=max((pairs[ij] for ij in combinations(sub,2)),default=(ZERO,U[sub[0]].u))
                    assert max(U[i].reg(mm) for i in sub)<=z+EPS
                    mean=max(ZERO,min(ONE,sum(U[i].A for i in sub)/sum(U[i].Q for i in sub)))
                    lim=sorted(roots[i] for i in sub)
                    actions=dict(off=ZERO,half=D('.5'),full=ONE,mm=mm,mean=mean,
                                 cap=lim[0],cap_mean=min(mean,lim[0]),rank1=min(mm,lim[0]))
                    if k==4:
                        actions['1112']=min(mm,lim[int(a==3)])
                        if c==D('.01'):
                            at=activity[a]
                            at.update(draws=1,positive_action=int(mm>0),prefix=int(sub==first),
                                      changed=int(actions['1112']>actions['rank1']),
                                      mm_below_second=int(mm<lim[1]))
                    for label,x in actions.items():
                        g,v,w=losses(x)
                        count=sum(v[i] for i in out)
                        if label in ('cap','cap_mean','rank1','1112'):
                            assert sum(v[i] for i in sub)<=int(label=='1112' and a==3)
                        terms=dict(draws=1,positions=n-k,breaches=count,any=int(count>0),
                                   tail=int(count>=h),mix=x,gain=sum(g[i] for i in out),
                                   worst=max(w[i] for i in out),
                                   downside=-sum(g[i] for i in out if g[i]<0),
                                   off_draws=int(x==0),
                                   different_from_rank1=int(abs(x-actions['rank1'])>EPS))
                        for design in designs:
                            if design=='uniform' or sub==first:
                                agg[design,label].update(terms)
                if k==4 and c==D('.01'):
                    for a,expected in enumerate(activity):
                        row=act.pop((name,a))
                        for field in ('draws','positive_action','prefix','changed','mm_below_second'):
                            assert int(row[field])==expected[field],(name,a,field,row,expected)
                            stats['activation']+=1
                for (design,label),m in agg.items():
                    key=(name,design,k,c,label)
                    row=rows.pop(key)
                    assert m['draws']==(comb(n,k) if design=='uniform' else 1)
                    m.update(n=n,d=sum(u.A<=0 for u in U),h=h,units_at_risk=caps_at_risk)
                    for field,val in m.items():
                        if field in ('mix','gain','downside','worst'):
                            den=m['positions' if field in ('gain','downside') else 'draws']
                            error=abs(D(row[field])-D(val)/den)
                            assert error<=D('1e-10'),(key,field,error)
                            gaps[field]=max(gaps[field],float(error))
                            stats['metrics']+=1
                        else:
                            assert int(row[field])==val,(key,field,val,row)
                            stats['off_and_distinct' if field in ('off_draws','different_from_rank1')
                                  else 'counts']+=1
                    stats['summaries']+=1
    assert not rows and not act
    assert stats==Counter(summaries=1508,counts=13572,off_and_distinct=3016,metrics=6032,activation=150)
    return dict(checks=dict(stats),max_absolute_error=dict(gaps))

if __name__=='__main__':
    print(json.dumps(audit(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]),
                     indent=2,sort_keys=True))

