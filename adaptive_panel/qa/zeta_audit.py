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
    return sum(v*(m&g).bit_count() for v,g in zip(sorted(set(w)),groups))


upper=F(sum(weight(m)*p.get(profile(m),0) for m in emit(4)),Z)
intercept=min(weight(m)+F(int(tab[allmask^m]),D*S) for m in emit(4))
lower=intercept-F(dualsum,5*D*S)
del tab
out=dict(lower=lower,upper=upper,gap=upper-lower,dual_intercept=intercept,risk=F(worst,Z))
for k,v in out.items():
    assert v==F(reply['all_designs'][k])
out.update(named_sets=comb(n,8),named_draws=comb(n,4),Z=Z,maximum=worst,lcm=D)
with open('recovery/hard_game.json',encoding='utf8') as f: data=json.load(f)
with open('recovery/hard_summary.json',encoding='utf8') as f: hard=json.load(f)
assert data['levels']==sorted(set(w)) and data['sizes']==[g.bit_count() for g in groups]
# The game weights below are type masses for the adversary, but weights
# per named draw for the sampler. Both are normalized after summation.
bundle=data
for cap in (572,573):
    data=bundle[str(cap)]
    p=weights('per_subset',P)
    b=weights('adversary',L)
    D=lcm(*(H[t] for t in b))
    T={t:D//H[t]*v for t,v in b.items()}
    Z=sum(p.get(profile(m),0) for m in emit(4))
    draw_support=sum(p.get(profile(m),0)>0 for m in emit(4))
    assert max(weight(m) for m in emit(4) if p.get(profile(m),0))==cap
    tab=tabulate(4,p,Z)
    worst=max(int(tab[allmask^mask]) for mask in emit(8))
    del tab
    total=D*sum(b.values())
    tab=tabulate(8,T,total)
    best=min(int(tab[allmask^m]) for m in emit(4) if weight(m)<=cap)
    del tab
    record=hard[str(cap)]
    assert F(worst,Z)==F(record['upper']) and F(best,total)==F(record['lower'])
    assert best*Z<=worst*total
    assert draw_support==record['draw_support'] and Z==record['Z']
    assert (best*5>total if cap==572 else worst*5<=Z)
    if cap==573:
        cost=F(sum(weight(m)*p.get(profile(m),0) for m in emit(4)),Z)
        assert cost==F(hard['feasible_design']['cost'])
    out[str(cap)]=dict(max_draw_avoidance=F(worst,Z),min_dual_avoidance=F(best,total),
                       lcm=D,positive_draws=draw_support)
with open('recovery/limited_primal_dual.json',encoding='utf8') as f: data=json.load(f)
assert data['levels']==sorted(set(w)) and data['sizes']==[g.bit_count() for g in groups]
p=weights('per_subset',P)
b=weights('dual',L)
D=lcm(*(H[t] for t in b))
S=data['dual_divisor']
T={t:D//H[t]*v for t,v in b.items()}
Z=sum(p.get(profile(m),0) for m in emit(4))
tab=tabulate(4,p,Z)
worst=max(int(tab[allmask^mask]) for mask in emit(8))
assert 5*worst<=Z and max(weight(m) for m in emit(4) if p.get(profile(m),0))==573
del tab
dualsum=D*sum(b.values())
tab=tabulate(8,T,dualsum)
upper=F(sum(weight(m)*p.get(profile(m),0) for m in emit(4)),Z)
intercept=min(weight(m)+F(int(tab[allmask^m]),D*S) for m in emit(4) if weight(m)<=573)
lower=intercept-F(dualsum,5*D*S)
del tab
out['capped']=dict(lower=lower,upper=upper,gap=upper-lower,dual_intercept=intercept,risk=F(worst,Z))
for key,val in out['capped'].items(): assert val==F(reply['capped_designs'][key])
out['capped'].update(lcm=D,Z=Z,maximum=worst)
print(json.dumps(out,indent=2,default=str))
