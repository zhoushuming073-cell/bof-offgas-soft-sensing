#!/usr/bin/env python3
"""Independent audit of the deterministic first-relaxation exchange argument.

Compare prefix saturation formula, all sign orders with exact quadratic
comparisons, direct scans over each x and j, and independent dual certificates.
No branch code is imported. A callable 'candidate' may be supplied for QA.
"""
from independent_oracle import C,rank_tail,oracle
from dual_certificate import sharp
from collections import Counter
import json

def scan(n,k,b,h):
    H=h+b-1
    L=n-h-b
    ell=k-b-1
    base=rank_tail(n,k,b,h)
    def value(j):
        return base+C(H,b)*C(j,ell)*(L-j)-sum(C(H,s)*C(j,k-s) for s in range(b))
    def actual(x,j):
        return base+C(x,b)*C(j,ell)*(L-j)-sum(C(h+t-1,t)*C(j+max(x-h-t,0),k-t)
                                                for t in range(b))
    vals=[value(j) for j in range(ell,L+1)]
    assert all(vals[j-ell]==actual(H,j) for j in range(ell,L+1))
    best=max(vals)
    assert best>=base+C(H,b)*(n-h-k+1)
    # Check normalized unimodality with cross products.
    delta=[(value(j+1)-value(j),C(j,ell)) for j in range(ell,L)]
    for (s,t),(u,v) in zip(delta,delta[1:]):
        assert s*v>t*u
    # Test the exchange proof locally for every nonsaturated x>=b, j>=ell.
    # Either a prefix-only change improves, or an exchange does not decrease.
    states=0
    for x in range(b,H):
        for j in range(ell,L):
            old=actual(x,j)
            gain=C(x,b-1)*C(j,ell)*(L-j)
            loss=sum(C(x,s)*C(j,k-1-s) for s in range(x-h+1))
            assert actual(x+1,j)-old==gain-loss
            if loss>=gain:
                assert j>ell and actual(x+1,j-1)>=old
            states+=1
    return best,ell+vals.index(best),states

def audit(limit=16,candidate=None):
    stats=Counter()
    for n in range(3,limit+1):
        for k in range(2,n):
            for b in range(1,k):
                ranks=(b,)*(k-1)+(b+1,)
                if n<=9:
                    direct=[oracle(n,k,ranks+(0,),z)[0][:-1] for z in (False,True)]
                for h in range(1,n-k+1):
                    x,j,s=scan(n,k,b,h)
                    y=rank_tail(n,k,k if b==k-1 else b,h)
                    stats['parameter_cells']+=1
                    stats['exchange_states']+=s
                    if n<=9:
                        assert direct[0][h-1]==x and direct[1][h-1]==y
                        stats['direct_tail_comparisons']+=2
                    if n<=10 or (n==limit and k<=5):
                        assert sharp(n,k,ranks,h=h).count==x
                        assert sharp(n,k,ranks,h=h,zero=True).count==y
                        stats['dual_tail_comparisons']+=2
                    if candidate is not None:
                        c=candidate(n,k,b,h)
                        assert (c['relaxed'],c['zero_tolerance'],c['j'])==(x,y,j)
                        stats['candidate_checks']+=1
    return dict(stats)

if __name__=='__main__':
    print(json.dumps(audit(),indent=2))

