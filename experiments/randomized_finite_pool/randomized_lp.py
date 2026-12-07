"""Finite-alphabet randomized adaptive certification LP and robust cell upper bound.
All probabilities are over policy randomness; tested with integer acquisition costs.
HiGHS candidate solutions are checked by exact rational primal/dual arithmetic.
"""
from itertools import product
from math import inf
from fractions import Fraction
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog

def solve(grids, groups, a, b, gamma, alpha=.05, beta=.05, robust=False):
    n=len(grids); sizes=[len(g) for g in grids]
    states=list(product(*(range(-1,k) for k in sizes)))
    root=(-1,)*n
    # actions -3 (negative), -2 (abstain), -1 (positive), or query i>=0
    idx={}; costs={}
    for s in states:
        opened={groups[i] for i,v in enumerate(s) if v>=0}
        for j in [-3,-2,-1]+[i for i,v in enumerate(s) if v<0]:
            idx[s,j]=len(idx)
            costs[s,j]=0 if j<0 else b[j]+(a[groups[j]] if groups[j] not in opened else 0)
    cap=len(idx); nv=cap+1
    eqrows=[]; eqcols=[]; eqvals=[]; eqrhs=[]
    rows=[]; cols=[]; vals=[]; rhs=[]
    def add(store, terms, target):
        rr,cc,vv,bb=store; k=len(bb)
        for c,v in terms:
            if v: rr.append(k);cc.append(c);vv.append(v)
        bb.append(target)
    eq=(eqrows,eqcols,eqvals,eqrhs); ub=(rows,cols,vals,rhs)
    for s in states:
        terms=[(idx[s,j],1) for j in [-3,-2,-1]+[i for i,v in enumerate(s) if v<0]]
        for i,v in enumerate(s):
            if v>=0:
                p=list(s);p[i]=-1;terms.append((idx[tuple(p),i],-1))
        add(eq,terms,int(s==root))
    cells=[]
    for g in grids:
        cells.append([(g[0] if k==0 else (g[k-1]+x)/2,
                       g[-1] if k==len(g)-1 else (x+g[k+1])/2) for k,x in enumerate(g)])
    worlds=list(product(*(range(k) for k in sizes)))
    for w in worlds:
        compatible=[s for s in product(*[(-1,v) for v in w])]
        val=sum(grids[i][v] for i,v in enumerate(w))
        L,U=(sum(cells[i][v][0] for i,v in enumerate(w)),sum(cells[i][v][1] for i,v in enumerate(w))) if robust else (val,val)
        pos=[(idx[s,-1],1) for s in compatible]; neg=[(idx[s,-3],1) for s in compatible]
        if L<=0<=U: add(ub,pos+neg,alpha)
        else:
            if L<=0: add(ub,pos,alpha)
            if U>=0: add(ub,neg,alpha)
        if U>=gamma: add(ub,[(i,-v) for i,v in pos],-(1-beta))
        if L<=-gamma: add(ub,[(i,-v) for i,v in neg],-(1-beta))
        terms=[(idx[s,j],costs[s,j]) for s in compatible for j,v in enumerate(s) if v<0]
        add(ub,terms+[(cap,-1)],0)
    E=coo_matrix((eqvals,(eqrows,eqcols)),shape=(len(eqrhs),nv)).tocsr()
    A=coo_matrix((vals,(rows,cols)),shape=(len(rhs),nv)).tocsr()
    c=np.zeros(nv);c[-1]=1
    fit=linprog(c,A_ub=A,b_ub=rhs,A_eq=E,b_eq=eqrhs,bounds=(0,None),method='highs')
    if fit.status==2:return dict(value=inf,states=len(states),worlds=len(worlds))
    assert fit.success,fit.message
    resid=max(float(np.max(A@fit.x-rhs)),float(np.max(abs(E@fit.x-eqrhs))),max(0.,-float(fit.x.min())))
    dual=float(np.dot(rhs,fit.ineqlin.marginals)+np.dot(eqrhs,fit.eqlin.marginals))
    dual_resid=max(0.,float(np.max(A.T@fit.ineqlin.marginals+E.T@fit.eqlin.marginals-c)),float(np.max(fit.ineqlin.marginals)))
    assert resid<1e-7 and dual_resid<1e-7 and abs(dual-fit.fun)<1e-6
    # Exact check for integer matrices; use decimal rational right-hand sides.
    assert all(float(v).is_integer() for v in A.data) and all(float(v).is_integer() for v in E.data)
    def rat(v): return [Fraction(float(x)).limit_denominator(10**6) for x in v]
    def matvec(M,x):
        M=M.tocsr()
        return [sum(int(M.data[k])*x[M.indices[k]] for k in range(M.indptr[i],M.indptr[i+1])) for i in range(M.shape[0])]
    xp=rat(fit.x); y=rat(fit.ineqlin.marginals); z=rat(fit.eqlin.marginals)
    br=[Fraction(str(v)) for v in rhs]; er=[Fraction(str(v)) for v in eqrhs]
    pr_ok=min(xp)>=0 and all(v<=w for v,w in zip(matvec(A,xp),br)) and matvec(E,xp)==er
    du_ok=max(y)<=0 and all(v+w<=int(t) for v,w,t in zip(matvec(A.T,y),matvec(E.T,z),c))
    dv=sum(v*w for v,w in zip(y,br))+sum(v*w for v,w in zip(z,er))
    exact=pr_ok and du_ok and dv==xp[-1]
    return dict(value=float(fit.fun),states=len(states),worlds=len(worlds),resid=resid,dual_resid=dual_resid,gap=abs(dual-fit.fun),rational_optimum=str(xp[-1]) if exact else None)

def fixed_cap(grids,groups,a,b,gamma):
    n=len(grids); widths=[g[-1]-g[0] for g in grids]
    return min(sum(b[i] for i in range(n) if m>>i&1)+sum(a[j] for j in {groups[i] for i in range(n) if m>>i&1})
               for m in range(1<<n) if sum(w for i,w in enumerate(widths) if not(m>>i&1))<gamma)

def main():
    cases=[('pivotal2',2,1,1,[0,0],[4],[1,3]),('pivotal3',3,1,1,[0,1,1],[3,5],[1,2,3]),
           ('margin2_n3',3,1,2,[0,1,1],[3,5],[1,2,3]),('margin3_n4',4,1,3,[0,0,1,1],[3,5],[1,1,1,1]),
           ('margin4_n4',4,1,4,[0,0,1,1],[3,5],[1,1,1,1]),('margin2_fine_n3',3,2,2,[0,1,1],[3,5],[1,2,3]),
           ('margin3_fine_n4',4,2,3,[0,0,1,1],[3,5],[1,1,1,1])]
    for name,n,res,gamma,g,a,b in cases:
        grids=[np.linspace(-1,1,2*res+1).tolist() for _ in range(n)]
        low=solve(grids,g,a,b,gamma); upper=solve(grids,g,a,b,gamma,robust=True)
        B=fixed_cap(grids,g,a,b,gamma); mix=.925*B
        assert low['value']<=mix+1e-7
        if name.startswith('pivotal'):assert abs(low['value']-mix)<1e-7
        print(name,'B=',B,'mix=',mix,'lower=',low,'robust_upper=',upper,flush=True)
if __name__=='__main__':main()
