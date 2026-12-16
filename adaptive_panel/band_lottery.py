"""Exact certificate for the post-hoc 1112 cost-band lottery.

No optimizer needed. Compare independent combinatorial rows with a colored
path DP. For k=4, h=8, alpha=1/3. This is NOT the primary 1/5 rule.
"""
from fractions import Fraction as F
from itertools import product
from math import comb,prod
import json
import numpy as np
from recovery import load_costs, K,H, HERE
from study import ensure,columns, caps, draws, optimum, decisions, strict_breaches
from stratified.quota import sharp_mixture, count_word, share_word
import csv

R=(1,1,1,2)
W=[89484115,94822645,105566815,107855593,183490207]
BUDGET=F(1,3)
LAMBDA=[F(30696833615,19741391288), F(19195983415,19741391288),
        F(46673482065,19741391288), F(913196480,2467673911)]
BETA=-F(10384636979,19741391288)
ACTIVE=[(0,1,2,8),(0,1,4,5),(0,1,5,4),(0,1,7,2)]


def mult(group,quota):
    return prod(comb(n,k) if 0<=k<=n else 0 for n,k in zip(group,quota))


def reduction(n,quotas):
    """Enumerate first h D, one P, then suffix with j_g D units per group."""
    for h0 in range(H+1):
        hits=(h0,H-h0)
        for pivot in range(2):
            rem=tuple(n[i]-hits[i] for i in range(2))
            left=tuple(rem[i]-(i==pivot) for i in range(2))
            if min(left)<0: continue
            for d in product(*(range(m+1) for m in left)):
                p=tuple(m-x for m,x in zip(left,d))
                row=[]
                for q in quotas:
                    baseline=mult(rem,q)-mult(d,q)
                    extra=sum(hits[i]*p[j]*mult(d,[x-(a==i)-(a==j) for a,x in enumerate(q)])
                              for i,j in product(range(2),repeat=2))
                    row.append(baseline+extra)
                yield (h0,pivot,*d),row


def evaluate(costs,weights,z):
    with (HERE/'evidence'/'air_moments.csv').open(encoding='utf8') as f:
        B,A,Q=columns(list(csv.DictReader(f)))
    cal,held=draws(len(costs),K,False)
    mm,pooled,adv=optimum(A,Q,cal)
    s=caps(B,A,Q,.01)
    action=decisions(mm,pooled,adv,s,cal)
    x=action['1112']
    ensure(np.array_equal(action['rank1'],x),'A must not identify adaptation')
    breaches=strict_breaches(x[:,None],s[held]).sum(axis=1)
    g=(x[:,None]*(2*A[held]-Q[held]*x[:,None])).mean(axis=1)
    masses=[weights[sum(costs[i]<=144 for i in C)] for C in cal]
    ensure(sum(masses)==z,'unnormalized')
    return dict(any=str(F(sum(m for m,v in zip(masses,breaches) if v),z)),
                tail=str(F(sum(m for m,v in zip(masses,breaches) if v>=H),z)),
                gain=round(sum(m*v for m,v in zip(masses,g))/z,10))


def check():
    costs=load_costs()
    groups=([a for a in costs if a<=144],[a for a in costs if a>144])
    n=tuple(map(len,groups))
    ensure(n==(7,17),'wrong cost bands')
    q=[(j,K-j) for j in range(K+1)]
    den=[mult(n,r) for r in q]
    z=sum(v*d for v,d in zip(W,den))
    allrows=dict(reduction(n,q))
    ensure(len(allrows)==744,'missing signed allocations')
    def loss(row):
        return F(sum(w*u for w,u in zip(W,row)),z)
    risk=max(map(loss,allrows.values()))
    ensure(risk==BUDGET and all(loss(allrows[x])==risk for x in ACTIVE),'unverified mass')
    # Every j has the same dual upper bound on its cheap-week count.
    for j,d in enumerate(den):
        ensure(j==BETA+sum(y*F(allrows[t][j],d) for y,t in zip(LAMBDA,ACTIVE)),
               'invalid dual component')
    low=F(sum(i*w*d for i,(w,d) in enumerate(zip(W,den))),z)
    ensure(min(LAMBDA)>=0 and low==BETA+BUDGET*sum(LAMBDA),'nonzero gap')
    a,b=(F(sum(g),len(g)) for g in groups)
    expected=K*b-(b-a)*low
    answer=sharp_mixture(n,dict(zip(q,W)),R,H)
    ensure(answer.total==z and answer.fraction==risk,'path check disagrees')
    witness=[count_word(n,k,R,answer.word,H) for k in q]
    ensure(loss(witness)==risk,'nonattaining word')
    separated=sum(F(W[j]*max(row[j] for row in allrows.values()),z) for j in range(K+1))
    uniform=F(max(sum(row) for row in allrows.values()),sum(den))
    ensure(uniform==F(3422,10626) and separated>risk,'wrong comparison')
    return dict(bands=n,type_sizes=den,weights=W,z=z,
                quota_probabilities=[F(w*d,z) for w,d in zip(W,den)],
                alpha=BUDGET,low_hours_weeks=low,expected_rows=expected,
                reduced_rows=len(allrows),distinct=len(set(map(tuple,allrows.values()))),
                constraints=[allrows[t] for t in ACTIVE],multipliers=LAMBDA,
                intercept=BETA,dp_states=answer.states,attaining_word=share_word(answer.word),
                witness_counts=witness,risk=risk,uniform=uniform,separate_suprema=separated,
                descriptive=evaluate(costs,W,z))


if __name__=='__main__':
    print(json.dumps(check(),indent=2,default=str))
