"""Exact matched-row counterexamples; numerical family minimax check.
No industrial data. All training examples have centered +/-1 features.
"""
from fractions import Fraction as F
from itertools import combinations, product
import numpy as np
from scipy.optimize import minimize

Z = list(product([-1, 1], repeat=2))

def fit(groups, ids):
    rows = [(z, y) for j in ids for z, y in groups[j]]
    n = len(rows)
    b = sum(y for z,y in rows)/n
    # Every group has identical 4-row orthogonal centered design, lambda=1.
    beta = tuple(sum(F(z[d])*(y-b) for z,y in rows)/(2*n) for d in range(2))
    return b, beta

def group(b, beta):
    return [(z, b+2*sum(v*x for v,x in zip(beta,z))) for z in Z]

def gain(model, panel):
    b, beta = model
    return sum((y-b)**2-(y-b-sum(v*x for v,x in zip(beta,z)))**2 for z,y in panel)/len(panel)

def family_counterexample():
    # two copies of each type; all 28 2-of-8 compositions eligible.
    types=[(F(-1,2),(F(1,2),F(1,2))), (F(1,2),(F(1,2),F(-1,2))),
           (F(0),(F(1,2),F(1,2))), (F(0),(F(1,2),F(-1,2)))]
    groups=[group(b,beta) for b,beta in types for _ in range(2)]
    models=[fit(groups,ids) for ids in combinations(range(8),2)]
    src=[(z,F(z[0])) for z in Z]
    assert len(models)==28
    assert min(gain(m,src) for m in models)==F(1,2)
    assert all(len(groups[i])==4 for i in range(8))
    assert fit(groups,range(8))==(F(0),(F(1,2),F(0)))
    lines=[]
    for model in models:
        p=gain(model,[((0,1),F(0))]); s=gain(model,[((0,1),F(1))])-p
        lines.append((p,s))
        assert p-abs(s)<=0<=p+abs(s)
    # Exact piecewise-linear extrema at endpoints or crossing points.
    xs={F(-1),F(1)}
    for (p,s),(q,t) in combinations(lines,2):
        if s!=t:
            x=(q-p)/(s-t)
            if -1<=x<=1: xs.add(x)
    hi=min(max(p+s*x for p,s in lines) for x in xs)
    lo=max(min(p+s*x for p,s in lines) for x in xs)
    assert hi==F(1,4) and lo==-F(1,4)
    print('family',len(models),'source min',min(gain(m,src) for m in models),'J+',hi,'J-',-lo,'fixed robust pairs',0)

def graph_counterexample():
    # Fixed baseline zero; all 2-of-4 subsets, same lambda, 8 rows.
    coeff=[(F(1,2),F(4)),(F(1,2),F(-4)),(F(3,2),F(8)),(F(3,2),F(-8))]
    groups=[group(F(0),v) for v in coeff]
    src=[(z,F(z[0])) for z in Z]
    tgt=[(z,F(z[0],2)) for z in Z]
    eligible=[]
    for ids in combinations(range(4),2):
        model=fit(groups,ids); ds,dt=gain(model,src),gain(model,tgt)
        if ds>0:eligible.append((ids,ds,dt))
        print('graph',ids,model,'source',ds,'target',dt)
    assert eligible==[((0,1),F(3,4),F(1,4)),((2,3),F(3,4),F(-3,4))]
    assert not set(eligible[0][0])&set(eligible[1][0])

def numerical(seed=20261208):
    rng=np.random.default_rng(seed); maxgap=0.; n=200
    for _ in range(n):
        H=rng.normal(size=(5,3)); p=rng.normal(size=5); eps=rng.uniform(.1,2)
        # primal minimize t with p+2Hr <= t and ||r||<=eps
        fun=lambda x:x[-1]
        c=[{'type':'ineq','fun':lambda x:x[-1]-p-2*H@x[:-1]},
           {'type':'ineq','fun':lambda x:eps**2-x[:-1]@x[:-1]}]
        a=minimize(fun,np.r_[np.zeros(3),max(p)],constraints=c,method='SLSQP',options={'ftol':1e-11,'maxiter':500})
        # dual maximize p^T w - 2 eps ||H^T w||, simplex
        d=minimize(lambda w:-p@w+2*eps*np.linalg.norm(H.T@w),np.ones(5)/5,
                   constraints=[{'type':'eq','fun':lambda w:w.sum()-1}],bounds=[(0,1)]*5,method='SLSQP',options={'ftol':1e-11,'maxiter':1000})
        # recompute feasible upper/lower even if optimizer stopped at a kink
        r=a.x[:-1]; r=r*min(1,eps/max(np.linalg.norm(r),1e-300))
        w=np.maximum(d.x,0);w/=w.sum()
        upper=max(p+2*H@r);lower=p@w-2*eps*np.linalg.norm(H.T@w)
        gap=upper-lower
        assert gap>=-1e-9 and gap<2e-5,(gap,a.message,d.message)
        maxgap=max(maxgap,gap)
    print('minimax',n,'max feasible primal-dual gap',maxgap)

if __name__=='__main__':
    family_counterexample();graph_counterexample();numerical()
