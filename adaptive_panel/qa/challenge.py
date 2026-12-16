#!/usr/bin/env python3
"""Supplemental adversarial API comparisons with independently verified potentials."""
from random import Random
from collections import Counter
from fractions import Fraction
from math import comb
import json
import dual_certificate as ref

def challenge(mod,ncases=400):
    rng=Random(8675309)
    stats=Counter()
    for case in range(ncases):
        n=rng.randint(2,17)
        k=rng.randint(1,min(9,n-1))
        table=tuple(rng.randrange(k+1) for _ in range(k+rng.randrange(2)))
        h=rng.randint(1,n-k)
        zero=(case%3==0)
        avg=(case%4<2)
        d=rng.randint(0,n) if case%4 else None
        observed=None
        if case%5:
            observed=rng.randint(0,k) if d is None else rng.randint(max(0,d-n+k),min(d,k))
        opts=dict(h=h,zero=zero,mean=avg,d=d,observed=observed)
        candidate=mod.sharp(n,k,table,**opts)
        req=ref.Request(n,k,table,**opts)
        x,G=ref.certify(req,True)
        assert Fraction(candidate.count,candidate.total)==x.ratio
        stats['bounds']+=1
        stats['dual_edges']+=ref.verify(req,candidate,G)
        stats['witnesses']+=1
        opts.pop('d')
        assert mod.witness_count(candidate.word,k,table,**opts)==candidate.count
        stats['candidate_word_replays']+=1
        # Test a different sign order, not only an optimized word.
        d=candidate.d
        w=list('D'*d+'P'*(n-d))
        if not zero: rng.shuffle(w)
        w=''.join(w)
        expected=ref.replay(req,w)
        assert mod.witness_count(w,k,table,**opts)==expected
        stats['nonoptimal_words']+=1
    for n,k in ((2,1),(3,1),(4,3),(5,3),(10,2),(24,4)):
        for alpha in (Fraction(1,1000000),Fraction(1,5),Fraction(1,2),Fraction(99,100)):
            h=next((h for h in range(1,n-k+1) if Fraction(comb(n-h,k),comb(n,k))<=alpha),None)
            assert mod.first_rank_design(n,k,alpha)==h
            stats['first_rank_design']+=1
    for args,kwargs in [((1,1,(1,)),{}),((5,2,(0,6)),{}),((4,2,(1,1)),{'d':4,'observed':1}),
                        ((4,2,(1,1)),{'h':3}),((3,2,(1,)),{}),((4,2,(0,1)),{'observed':3}),
                        ((3,2,(1,True)),{}),((True,2,(0,1)),{})]:
        try: mod.sharp(*args,**kwargs)
        except ValueError: stats['invalid_rejected']+=1
        else: raise RuntimeError((args,kwargs))
    return dict(stats)

if __name__=='__main__':
    import certificate as cand
    print(json.dumps(challenge(cand),indent=2))
