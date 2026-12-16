"""Independent geometry enumeration versus quota DP; uses only integer arithmetic."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations,product
import json
from math import comb,prod

from quota import (sharp,fixed,count_word,first_relaxation,first_relaxation_mixture,
                   sharp_mixture,rank1_profile)


def color_sequences(remaining,prefix=()):
    if not any(remaining):
        yield prefix
    else:
        for j,n in enumerate(remaining):
            if n:
                yield from color_sequences(remaining[:j]+(n-1,)+remaining[j+1:],(*prefix,j))


def sample_subsets(colors,quotas):
    return [tuple(sorted(j for sub in parts for j in sub)) for parts in
            product(*(combinations([i for i,g in enumerate(colors) if g==j],q)
                      for j,q in enumerate(quotas)))]


def geometry_votes(word,subsets,zero):
    """Scale x by 6*8^(n+1). B is chosen so signs and safe caps realize the word.

    At c=3: P has A'=2*s and 36*scale^2*cB=12*s^2, D has A'=0 and
    36*scale^2*cB=36*s^2, both cap at 6*s. Here scale=8^(n+1).
    At c=0: P has A'=3*s and cap=6*s; D cap=0. No square roots or floats.
    """
    n=len(word)
    s=[8**(i+1) for i in range(n)]
    signs=[d for g,d in word]
    F=(3 if zero else 2)
    A=[F*v*(1-d) for v,d in zip(s,signs)]
    lim=[6*v if not(zero and d) else 0 for v,d in zip(s,signs)]
    rhs=[(0 if zero else 36 if d else 12)*v*v for d,v in zip(signs,s)]
    for cal in subsets:
        a=sum(signs[i] for i in cal)
        cap=sorted(lim[i] for i in cal)
        x=(min(A[i] for i in cal)+max(A[i] for i in cal))//2
        scores=[0]
        for z in cap:
            t=min(x,z)
            scores.append(sum(t*t-2*A[j]*t>rhs[j] for j in range(n) if j not in cal))
        yield a,scores


def brute(shapes,maps,zero):
    dims,quotas=shapes
    n,k=sum(dims),sum(quotas)
    out={}
    direct=0
    for colors in color_sequences(dims):
        subsets=sample_subsets(colors,quotas)
        flags=(tuple([1]*d+[0]*(n-d)) for d in range(n+1)) if zero else product((0,1),repeat=n)
        for sign in flags:
            d=tuple(sum(a for g,a in zip(colors,sign) if g==j) for j in range(len(dims)))
            word=tuple(zip(colors,sign))
            votes=tuple(geometry_votes(word,subsets,zero))
            direct+=len(votes)*k
            record=out.setdefault(d,[[0]*(n-k+1) for _ in maps])
            for rr,target in zip(maps,record):
                counts=[0]*(n-k+1)
                for a,res in votes:
                    rank=rr[a] if a<k else 0
                    v=res[rank]
                    counts[v]+=1
                score=sum(v*count for v,count in enumerate(counts))
                target[0]=max(target[0],score)
                tail=0
                for h in range(n-k,0,-1):
                    tail+=counts[h]
                    target[h]=max(target[h],tail)
    return out,direct


def direct_score(word,k,r,h,zero=False,mean=False):
    votes=geometry_votes(word,sample_subsets([g for g,d in word],k),zero)
    val=(row[r[a] if a<len(r) else 0] for a,row in votes)
    return sum(val) if mean else sum(v>=h for v in val)


def cases():
    shapes=(((2,2),(1,1)),((2,3),(1,2)),((3,3),(2,1)),((2,4),(2,1)),
            ((3,4),(1,2)),((1,2,2),(0,1,1)),((1,2,2),(1,0,2)),
            ((2,2,2),(1,1,1)),((2,3),(0,2)),((4,),(2,)))
    tried=defaultdict(int)
    for dims,quotas in shapes:
        n,k=sum(dims),sum(quotas)
        maps=tuple(product(range(k+1),repeat=k))
        for zero in (False,True):
            expected,direct=brute((dims,quotas),maps,zero)
            tried['direct_geometric_loss_decisions']+=direct
            for ik,ranks in enumerate(maps):
                for h in range(0,n-k+1):
                    ans=sharp(dims,quotas,ranks,max(1,h),zero=zero,mean=h==0)
                    assert ans.count==max(row[ik][h] for row in expected.values())
                    assert direct_score(ans.word,quotas,ranks,max(1,h),zero,mean=h==0)==ans.count
                    assert count_word(dims,quotas,ranks,ans.word,max(1,h),zero=zero,mean=h==0)==ans.count
                    tried['sharp_'+('tail' if h else 'mean')]+=1
                    tried['attainers']+=1
                    if h and len(set(ranks))==1 and ranks[0]:
                        v,total,_=fixed(dims,quotas,ranks[0],h)
                        assert (v,total)==(ans.count,ans.total)
                        tried['constant_shortcut']+=1
                    if not ik%7:  # systematic full composition cross-check, not random tests
                        for d,record in expected.items():
                            local=sharp(dims,quotas,ranks,max(1,h),d=d,zero=zero,mean=h==0)
                            assert local.count==record[ik][h]
                            tried['fixed_compositions']+=1
    for n,k in (((3,4),(1,2)),((1,2,2),(0,1,1)),((7,17),(2,2)),((7,6),(2,2)),
                ((6,6),(2,2)),((10,9),(2,2)),((11,10),(2,2)),((12,12),(2,2))):
        tail,den,word=rank1_profile(n,k)
        r=(1,)*sum(k)
        for h,u in enumerate(tail,1):
            assert fixed(n,k,1,h)[:2]==(u,den)
            assert direct_score(word,k,r,h)==u
            tried["single_word_rank1_tails"]+=1
        mm=sharp(n,k,r,mean=True)
        assert mm.count==sum(tail) and mm.total==den*(sum(n)-sum(k))
        tried["rank1_mean_profiles"]+=1
    return dict(tried)


def exact_main():
    dims,qs=(12,12),(2,2)
    out={}
    for r in ((1,1,1,1),(1,1,1,2)):
        for zero,mean in product((False,True),repeat=2):
            v=sharp(dims,qs,r,8,zero=zero,mean=mean)
            assert direct_score(v.word,qs,r,8,zero,mean)==v.count
            out[('zero' if zero else 'positive')+'_'+('mean' if mean else 'tail')+'_'+''.join(map(str,r))]=[v.count,v.total]
    assert out['positive_tail_1112']==[2156,4356]
    assert out['positive_mean_1112']==[30032,87120]
    assert out['positive_tail_1111']==out['zero_tail_1111']==out['zero_tail_1112']==[784,4356]
    for n,k,h in (((12,12),(2,2),8),((7,6),(2,2),4),((6,6),(2,2),4),
                  ((11,10),(2,2),7),((10,9),(2,2),6)):
        one=first_relaxation(n,k,h)
        check=sharp(n,k,(1,1,1,2),h)
        assert one.fraction==check.fraction
        assert direct_score(one.word,k,(1,1,1,2),h)==one.count
    return out


def verify_mixtures():
    # Exhaustive physical checks for common-word optimization, including
    # unequal mass per admissible draw (not equal mass per quota).
    configs=(
        ((3,4),{(0,3):2,(1,2):1,(2,1):3,(3,0):1}),
        ((3,3),{(1,2):3,(2,1):7}),
        ((3,3),{(0,2):1,(1,1):1,(2,0):1}),
        ((2,2,2),{(1,1,1):4,(2,1,0):1,(0,2,1):3}),
        ((1,4),{(0,3):9,(1,2):1}))
    checks=defaultdict(int)
    for n,w in configs:
        N,K=sum(n),sum(next(iter(w)))
        R=(1,)*(K-1)+(2,)
        for zero in (False,True):
            expected=[0]*(N-K+1)
            for col in color_sequences(n):
                sets={q:sample_subsets(col,q) for q in w}
                signset=([1]*d+[0]*(N-d) for d in range(N+1)) if zero else product((0,1),repeat=N)
                for sign in signset:
                    word=tuple(zip(col,sign))
                    hist=[0]*(N-K+1)
                    for q,m in w.items():
                        for a,vals in geometry_votes(word,sets[q],zero):
                            x=vals[R[a] if a<K else 0]
                            hist[x]+=m
                            checks["weighted_draw_replays"]+=1
                    expected[0]=max(expected[0],sum(v*j for j,v in enumerate(hist)))
                    for h in range(1,N-K+1):
                        expected[h]=max(expected[h],sum(hist[h:]))
            for h,E in enumerate(expected):
                v=sharp_mixture(n,w,R,max(1,h),mean=h==0,zero=zero)
                assert v.count==E and sum(m*direct_score(v.word,q,R,max(1,h),zero,h==0)
                                          for q,m in w.items())==E
                checks["mixture_tails_and_means"]+=1
                if h and not zero:
                    W=first_relaxation_mixture(n,w,h)
                    assert (W.count,W.total)==(v.count,v.total)
                    assert sum(m*direct_score(W.word,q,R,h) for q,m in w.items())==E
                    checks["weighted_first_relaxation_shortcut"]+=1
    return dict(checks)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions are required.")
    print(json.dumps(dict(small=cases(),primary=exact_main(),mixtures=verify_mixtures()),indent=2,sort_keys=True))
