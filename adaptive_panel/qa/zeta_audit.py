"""Independent named-subset proof, no LP/orbit-matrix code.

Run from adaptive_panel: python -B qa/zeta_audit.py.
One 2^24-cell int64 working array (128 MiB) is alive at a time.
"""
import csv,json,numpy as np
from fractions import Fraction as F
from math import lcm,comb
from itertools import combinations
from collections import Counter

if not __debug__:
    raise RuntimeError('No -O')
with open('recovery/primal_dual.json',encoding='utf8') as f: data=json.load(f)
with open('recovery/summary.json',encoding='utf8') as f: reply=json.load(f)
with open('evidence/air_moments.csv',encoding='utf8') as f:
    w=[int(t['n']) for t in csv.DictReader(f)]
n=len(w)
assert n==24
allmask=(1<<n)-1
groups=[sum(1<<i for i,s in enumerate(w) if s==x) for x in sorted(set(w))]
assert sorted(set(w))==data['levels'] and [g.bit_count() for g in groups]==data['sizes']


def emit(k):
    for tup in combinations(range(n),k):
        yield sum(1<<i for i in tup)


def profile(mask):
    return tuple((g&mask).bit_count() for g in groups)


P=sorted(set(profile(m) for m in emit(4)))
H=Counter(profile(m) for m in emit(8))
L=sorted(H)


def weights(key,types):
    assert all(type(j)==int and 0<=j<len(types) for j,v in data[key])
    p={types[j]:v for j,v in data[key]}
    assert len(p)==len(data[key]) and min(p.values())>=0 and all(type(v)==int for v in p.values())
    return p


p=weights('per_subset',P)
b=weights('dual',L)
D=lcm(*(H[t] for t in b))
S=data['dual_divisor']
assert S==10**12
T={t:D//H[t]*v for t,v in b.items()}


def tabulate(k,values,expected):
    assert 0<expected<2**63
    st=np.zeros(1<<n,dtype=np.int64)
    for m in emit(k):
        st[m]=values.get(profile(m),0)
    for i in range(n):
        block=st.reshape((-1,2,1<<i))
        block[:,1,:]+=block[:,0,:]
    assert int(st[-1])==expected
    return st


Z=sum(p.get(profile(m),0) for m in emit(4))
tab=tabulate(4,p,Z)
worst,m=max((int(tab[allmask^mask]),mask) for mask in emit(8))
assert 5*worst<=Z
wt=tuple(reply['all_designs']['worst_h_type'])
wm=next(mask for mask in emit(8) if profile(mask)==wt)
assert int(tab[allmask^wm])==worst
del tab
dualsum=D*sum(b.values())
tab=tabulate(8,T,dualsum)


def weight(m):
    return sum(v*(m&g).bit_count() for v,g in zip(data['levels'],groups))


upper=F(sum(weight(m)*p.get(profile(m),0) for m in emit(4)),Z)
intercept=min(weight(m)+F(int(tab[allmask^m]),D*S) for m in emit(4))
lower=intercept-F(dualsum,5*D*S)
del tab
out=dict(lower=lower,upper=upper,gap=upper-lower,dual_intercept=intercept,risk=F(worst,Z))
for k,v in out.items():
    assert v==F(reply['all_designs'][k])
out.update(named_sets=comb(n,8),named_draws=comb(n,4),Z=Z,maximum=worst,lcm=D)
print(json.dumps(out,indent=2,default=str))
