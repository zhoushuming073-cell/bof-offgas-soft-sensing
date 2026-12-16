"""Cost-aware fixed-rank label recovery (retrospective, not a field study).

Run from adaptive_panel: python -B recovery.py [--write DEST].
Only the mask counts are used in design. Paired outcomes are accessed after
every distribution is constructed. No network or SciPy is needed for replay.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod
from pathlib import Path
import csv
import json

import numpy as np
from study import HERE, caps, columns, decisions, draws, ensure, optimum, strict_breaches

ALPHA = F(1, 5)
PAPER = HERE / 'recovery'
K, H = 4, 8


def load_costs():
    with (HERE/'evidence'/'air_moments.csv').open(encoding='utf8') as f:
        costs = [int(row['n']) for row in csv.DictReader(f)]
    ensure(len(costs) == 24 and sum(costs) == 3499, 'record mask has changed')
    return costs


def ceiling_rows(costs, k, h, rank=1):
    """Exact extremal scores for all total-cost ceilings by the swap lemma."""
    n = len(costs)
    ensure(1 <= h <= n-k and 1 <= rank <= k, 'infeasible design')
    high = set(sorted(range(n), key=costs.__getitem__, reverse=True)[:h+rank-1])
    multiplicity, failure = Counter(), Counter()
    for C in combinations(range(n), k):
        burden = sum(costs[i] for i in C)
        multiplicity[burden] += 1
        failure[burden] += int(len(high.intersection(C)) < rank)
    N = bad = total = 0
    for t in sorted(multiplicity):
        N += multiplicity[t]
        bad += failure[t]
        total += t*multiplicity[t]
        yield dict(limit=t, count=N, hits=bad, rows=total, risk=F(bad,N), cost=F(total,N))


def monotone(rows, alpha):
    """Two-vertex LP with an exact supporting line; no numerical optimizer."""
    low = [t for t in rows if t['risk'] <= alpha]
    high = [t for t in rows if t['risk'] > alpha]
    ensure(low, 'no feasible ceiling mixture')
    best, support = min((t['cost'], [(t['limit'], F(1))]) for t in low)
    for t in high:
        for u in low:
            p = (alpha-u['risk'])/(t['risk']-u['risk'])
            cost = p*t['cost']+(1-p)*u['cost']
            if cost < best:
                best, support = cost, [(t['limit'], p), (u['limit'], 1-p)]
    # cost + lambda * (risk-alpha) >= best for every ceiling, hence for mixtures.
    lam = max([F(0)] + [(best-t['cost'])/(t['risk']-alpha) for t in high])
    ensure(all(t['cost']+lam*(t['risk']-alpha) >= best for t in rows), 'invalid lower bound')
    return support, best, lam


def orbits(sizes, k):
    """All feasible multiplicity vectors of a k-subset in lexicographic order."""
    def it(rem, j, taken):
        if j == len(sizes)-1:
            if rem <= sizes[j]:
                yield taken+[rem]
            return
        for m in range(min(rem,sizes[j])+1):
            yield from it(rem-m, j+1, taken+[m])
    return np.array(list(it(k, 0, [])), dtype=np.int16)


def matrix(sizes, C, H):
    """Number of subsets of type C avoiding a fixed H of the given type."""
    out = np.ones((len(H), len(C)), dtype=np.int64)
    for j, d in enumerate(sizes):
        lut = np.array([[comb(d-y,x) for x in range(int(C[:,j].max())+1)]
                        for y in range(int(H[:,j].max())+1)], dtype=np.int64)
        out *= lut[H[:,j,None], C[None,:,j]]
    return out


def structure(costs):
    levels, sizes = zip(*sorted(Counter(costs).items()))
    C, T = orbits(sizes,K), orbits(sizes,H)
    D = [prod(comb(d,int(x)) for d,x in zip(sizes,row)) for row in C]
    price = list(map(int, C @ np.array(levels,dtype=np.int64)))
    ensure(sum(D) == comb(len(costs),K), 'incomplete k-orbits')
    ensure(sum(prod(comb(d,int(x)) for d,x in zip(sizes,row)) for row in T)
           == comb(len(costs),H), 'incomplete h-orbits')
    return levels, sizes, C, T, D, price


def support_vector(pairs, n):
    z = [0]*n
    for ix,w in pairs:
        ensure(type(ix) is int and type(w) is int and 0 <= ix < n and w>0 and z[ix]==0,
               'invalid or duplicate certificate component')
        z[ix]=w
    return z


def unrestricted(costs, cert, ceiling=None):
    """Exact primal/dual check. Sparse integer weights, not solver tolerances."""
    levels,sizes,C,T,D,price = structure(costs)
    ensure(list(levels)==cert['levels'] and list(sizes)==cert['sizes'], 'wrong groups')
    a = support_vector(cert['per_subset'], len(C))
    b = support_vector(cert['dual'], len(T))
    if ceiling is not None:
        ensure(all(w<=ceiling or not x for x,w in zip(a,price)), 'hard cap violated')
    S = cert['dual_divisor']
    ensure(type(S) is int and S>0 and sum(a)>0, 'invalid normalization')
    # All entries nonnegative, M[t,s] <= D[s] <= max(D). Bound total products.
    ensure(max(D)*max(sum(a),sum(b)) < 2**63 and max(D)<2**63, 'int64 capacity')
    Z = sum(x*d for x,d in zip(a,D))
    hits, dual = [], np.zeros(len(C), dtype=np.int64)
    for start in range(0,len(T),256):
        block = T[start:start+256]
        M = matrix(sizes,C,block)
        ensure(np.all(M.sum(axis=1)==comb(len(costs)-H,K)), 'bad avoidance row')
        hits.extend(map(int,M@np.array(a,dtype=np.int64)))
        dual += np.array(b[start:start+len(block)],dtype=np.int64)@M
    risk = F(max(hits),Z)
    ensure(risk<=ALPHA, 'unrestricted design is infeasible')
    upper = F(sum(x*d*t for x,d,t in zip(a,D,price)),Z)
    mu = min(t+F(int(y),S*d) for t,y,d in zip(price,dual,D) if ceiling is None or t<=ceiling)
    lower = mu-ALPHA*F(sum(b),S)
    ensure(0 <= upper-lower < F(1,10000), 'unrestricted gap exceeds certificate threshold')
    result = dict(k_types=len(C), h_types=len(T), h_sets=comb(len(costs),H), total_weight=Z,
                  positive_types=sum(x>0 for x in a), positive_duals=sum(y>0 for y in b),
                  worst_h_type=list(map(int,T[hits.index(max(hits))])),
                  dual_intercept=mu, lower=lower, upper=upper, gap=upper-lower, risk=risk)
    order = {v:i for i,v in enumerate(levels)}
    weight = {tuple(map(int,row)):x for row,x in zip(C,a)}
    def draw_weight(sub):
        key = [0]*len(levels)
        for i in sub:
            key[order[costs[i]]] += 1
        return F(weight[tuple(key)],Z)
    return result, draw_weight


def inverse(n,h,alpha):
    """Nonvacuous decisions only. None if k<=n-h never suffices."""
    for k in range(1,n-h+1):
        r = F(comb(n-h,k),comb(n,k))
        if r<=alpha:
            return dict(k=k,m=n-k,risk=r,previous=F(comb(n-h,k-1),comb(n,k-1)))
    return None


def empirical(distributions, cost):
    """Uniform and nonuniform replay of the same capped minimax rule."""
    with (HERE/'evidence'/'air_moments.csv').open(encoding='utf8') as f:
        rows = list(csv.DictReader(f))
    B,A,Q = columns(rows)
    cal,held = draws(len(rows),K,False)
    mm,pooled,adv = optimum(A,Q,cal)
    s = caps(B,A,Q,.01)
    x = decisions(mm,pooled,adv,s,cal)['rank1']
    v = strict_breaches(x[:,None],s[held]).sum(axis=1)
    g = (x[:,None]*(2*A[held]-Q[held]*x[:,None])).mean(axis=1)
    ensure(len(cal)==len(cost), 'sample ordering')
    idx=np.argsort(s)
    ensure((idx[:2]==[18,10]).all() and s[idx[1]]<s[idx[2]], 'risk ordering')
    missing_19=np.all(cal!=18,axis=1)
    missing_11=np.all(cal!=10,axis=1)
    ensure(np.array_equal(v>=1,missing_19) and np.array_equal(v>=2,missing_19&missing_11),
           'measured event identity')
    result = {}
    for name, p in distributions.items():
        ensure(len(p)==len(cost) and min(p)>=0 and sum(p)==1, 'invalid masses')
        result[name] = dict(cost=sum(x*t for x,t in zip(p,cost)),
                            any=sum(x for x,w in zip(p,v) if w),
                            expected_count=sum(x*int(w) for x,w in zip(p,v)),
                            inclusion_19=sum(x for x,w in zip(p,missing_19) if not w),
                            inclusion_11=sum(x for x,w in zip(p,missing_11) if not w),
                            above_576=sum((x for x,t in zip(p,cost) if t>576),F(0)),
                            above_646=sum((x for x,t in zip(p,cost) if t>646),F(0)),
                            batch=sum((x for x,w in zip(p,v) if w>=H),F(0)),
                            gain=round(sum(float(x)*y for x,y in zip(p,g)),10),
                            max_rows=max(t for x,t in zip(p,cost) if x>0))
    return result


def compute():
    costs = load_costs()
    rows = list(ceiling_rows(costs,K,H))
    ix = {z['limit']:z for z in rows}
    hard = min(t for t in ix if ix[t]['risk']<=ALPHA)
    support,best,lam = monotone(rows,ALPHA)
    cert = json.loads((PAPER/'primal_dual.json').read_text(encoding='utf8'))
    lp,weight = unrestricted(costs,cert)
    capped=json.loads((PAPER/'limited_primal_dual.json').read_text(encoding='utf8'))
    limited,weight573 = unrestricted(costs,capped,ceiling=573)
    cal = list(combinations(range(len(costs)),K))
    cost = [sum(costs[i] for i in C) for C in cal]
    def mix(weights):
        return [sum((p/ix[t]['count'] for t,p in weights if z<=t),F(0)) for z in cost]
    dist = {name:mix([(t,F(1))]) for name,t in [('uniform',max(cost)),('576',576),('hard',hard)]}
    dist['monotone'] = mix(support)
    dist['all'] = [weight(sub) for sub in cal]
    dist['limited'] = [weight573(sub) for sub in cal]
    obs = empirical(dist,cost)
    for name,t in [('uniform',max(cost)),('576',576),('hard',hard)]:
        ensure(obs[name]['cost']==ix[t]['cost'],'ceiling mismatch')
        obs[name]['risk']=ix[t]['risk']
    obs['monotone']['risk']=sum(p*ix[t]['risk'] for t,p in support)
    obs['all']['risk']=lp['risk']
    obs['limited']['risk']=limited['risk']
    ensure(obs['limited']['max_rows']==573 and obs['limited']['cost']==limited['upper']
           and lp['upper']<limited['lower']<limited['upper']<best, 'hard-cap comparison')
    ensure(obs['monotone']['cost']==best and obs['monotone']['risk']==ALPHA,
           'invalid restricted optimum')
    ensure(obs['all']['cost']==lp['upper']<best and hard==646,'design contrast')
    results = dict(inverse={str(h):inverse(len(costs),h,ALPHA) for h in [1,2,4,8]},
                   ceilings=len(rows), first_hard=hard, monotone=support,
                   monotone_multiplier=lam, all_designs=lp, capped_designs=limited, replay=obs)
    return rows, results


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--write',type=Path,help='emit the two exhibits instead of checking the released copies')
    options=p.parse_args()
    rows,summary=compute()
    output=json.dumps(summary,indent=2,default=str,ensure_ascii=False)+'\n'
    table=','.join(rows[0])+'\n'+''.join(','.join(map(str,x.values()))+'\n' for x in rows)
    if options.write:
        options.write.mkdir(exist_ok=True,parents=True)
        (options.write/'summary.json').write_text(output,encoding='utf8')
        (options.write/'ceilings.csv').write_text(table,encoding='utf8')
    else:
        ensure((PAPER/'summary.json').read_text(encoding='utf8')==output,'summary mismatch')
        ensure((PAPER/'ceilings.csv').read_text(encoding='utf8')==table,'ceiling table mismatch')
    print(output,end='')


if __name__=='__main__':
    main()
