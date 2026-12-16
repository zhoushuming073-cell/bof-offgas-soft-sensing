#!/usr/bin/env python3
"""Read-only audit for the released certificates, frontiers and prefix tables.

Run from the qa directory as python -B tables_audit.py .. where '..' is the
study root. No production methods are called. Possibility denominators and the
returned word are checked even when the maximizing word is nonunique.
"""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
from collections import Counter,defaultdict
from math import comb
from functools import lru_cache
import csv,json,sys
from independent_panel import Unit,pair,avg,D,ZERO,ONE
from dual_certificate import Request,Claim,certify,verify

def read(p):
    with p.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))

def source(p):
    out=defaultdict(list)
    for file in [*(p/'evidence'/f for f in ('air_moments.csv','mox_moments.csv','london_moments.csv','london_converted.csv')),
                 p/'inputs'/'historical.csv']:
        for r in read(file):
            if r.get('domain','T')=='T':
                out[r['panel']].append(Unit(r))
    assert len(out)==27
    return out

@lru_cache(maxsize=96)
def independently_certify(req):
    return certify(req,True)

def verify_row(z,k,d=None):
    n=int(z['n'])
    policy=tuple(map(int,z['map']))
    assert len(policy)==k
    q=Request(n,k,policy,h=int(z['h'] or 1),d=d,zero=z['tolerance']=='zero',mean=z['metric']=='mean')
    x=Claim(int(z['numerator']),int(z['denominator']),int(z['worst_d']),z['witness'])
    y,graph=independently_certify(q)
    assert y.ratio==x.ratio and y.total==x.total
    return verify(q,x,graph,brute_limit=512)

def audit(p):
    src=source(p)
    root=p/'results'
    design=json.loads((root/'design.json').read_text(encoding='utf8'))
    S=Counter()
    budgets=defaultdict(dict)
    unique=set()
    for z in read(root/'certificates.csv'):
        n,k=int(z['n']),int(z['k'])
        tag=n,z['map'],z['metric'],z['tolerance']
        assert tag not in unique
        unique.add(tag)
        h=int(z['h'])
        H=next(i for i in range(1,n-k+1) if 5*comb(n-i,k)<=comb(n,k))
        assert h==(1 if z['metric']=='any' else H)
        assert int(z['rank_sum'])==sum(map(int,z['map']))
        assert int(z['selected'])==int(z['map']=='1111')
        assert int(z['positive_batch_feasible'])==int(z['map']=='1111')
        assert (z['role']=='primary')==(n==24)
        S['dual_inequalities']+=verify_row(z,k)
        S['rank_certificates']+=1
        if z['metric']=='batch' and z['tolerance']=='positive':
            budgets[n][z['map']]=int(z['numerator'])
    assert S['rank_certificates']==840
    ordered=[]
    assert set(budgets)=={24,12,19,21}
    for n,T in budgets.items():
        assert set(T)==set(''.join(v) for v in combinations_with_replacement('1234',4))
        N=comb(n,4)
        H=next(i for i in range(1,n-3) if 5*comb(n-i,4)<=N)
        B=design[str(n)]
        assert B['k']==4 and B['h']==H and B['denominator']==N
        assert B['maps']==35 and B['prior_numerator']==comb(n-H+1,4)
        assert B['feasible']==1 and B['fixed']==B['selected']==[1]*4
        assert B['first_price']['relaxed']==T['1112']
        assert B['first_price']['fixed']==T['1111']==comb(n-H,4)
        assert T['1111']*5<=N<T['1112']*5
        prev=None
        for cap in sorted(set(T.values())):
            feasible=[r for r in T if T[r]<=cap]
            chosen=max(feasible,key=lambda t:(sum(map(int,t)),t))
            if chosen!=prev:
                ordered.append((n,4,H,cap,N,chosen,sum(map(int,chosen)),
                                max(int(r[0]) for r in feasible if len(set(r))==1)))
                prev=chosen
    actual=[tuple([int(v) if k!='chosen' else v for k,v in r.items()]) for r in read(root/'frontier.csv')]
    assert sorted(actual)==sorted(ordered)
    S['frontier_breakpoints']=len(actual)
    expected=set()
    for panel,U in src.items():
        if panel.startswith('UCI551'): continue
        n=len(U); k=2 if n<10 else 4
        for r in (['11'] if k==2 else ['1111','1112']):
            for tol in ('positive','zero'):
                for info in ('unknown_d','oracle_d'):
                    for h in [*map(str,range(1,n-k+1)),'']:
                        expected.add((panel,r,tol,info,h))
    for z in read(root/'tails.csv'):
        U=src[z['panel']]
        expected.remove(tuple(z[k] for k in ('panel','map','tolerance','information','h')))
        assert len(U)==int(z['n'])
        d=None if z['information']=='unknown_d' else sum(u.A<=0 for u in U)
        assert bool(z['h'])==(z['metric']=='tail')
        S['dual_inequalities']+=verify_row(z,int(z['k']),d)
        S['other_certificates']+=1
    assert not expected
    expected={(name,k) for name,U in src.items() if len(U)>=10 for k in range(1,len(U))}
    pp={}
    for v in read(root/'ordered_sensitivity.csv'):
        name,k=v['panel'],int(v['k'])
        expected.remove((name,k))
        U=src[name]
        cal=U[:k]
        test=U[k:]
        if name not in pp:
            pp[name]={(i,j):pair(U[i],U[j]) for i,j in combinations(range(len(U)),2)}
        opt=U[0].u if k==1 else max(pp[name][s] for s in combinations(range(k),2))[1]
        x=min(opt,min(t.root(D('.01')) for t in cal))
        breaches=sum(x>u.root(D('.01')) for u in test)
        loss=avg([max(ZERO,-u.g(x)) for u in test])
        assert k==int(v['last_calibration_unit']) and k+1==int(v['first_test_unit'])
        assert int(v['positions'])==len(test) and int(v['breaches'])==breaches
        assert int(v['observed_D'])==sum(u.A<=0 for u in cal)
        for label,value in (('mix',x),('gain',avg([u.g(x) for u in test])),
                            ('worst',max(u.reg(x) for u in test)),('downside',loss)):
            assert abs(float(v[label])-float(value))<1e-9
        S['chronological_splits']+=1
    assert not expected
    return dict(S)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("enable assertions")
    print(json.dumps(audit(Path(sys.argv[1])),indent=2))

