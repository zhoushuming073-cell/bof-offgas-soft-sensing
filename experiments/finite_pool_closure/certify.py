"""Finite-pool certification: no iid assumption. All supports refer to clipped outcomes."""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

TOL=1e-12

def atoms(groups,bundle):
    x=np.stack([v for _,v in groups]); y,p,q=x.transpose(2,0,1)
    n,m=y.shape; c=(p*p-q*q)/(n*m); s=2*(q-p)/(n*m)
    if bundle:
        assert np.max(np.ptp(y,axis=1))<TOL
        c=c.sum(1); s=s.sum(1); y=y[:,0]; g=np.arange(n)
    else:
        c=c.ravel(); s=s.ravel(); y=y.ravel(); g=np.repeat(np.arange(n),m)
    l=np.minimum(c,c+s); u=np.maximum(c,c+s); d=c+s*y
    assert np.all(d>=l-TOL) and np.all(d<=u+TOL)
    return l,u,d,g

def frontier(v,g,a,b=1):
    """Exact maximum additive reward for every integer budget; reconstruct optimum."""
    assert isinstance(a,int) and isinstance(b,int) and a>=0 and b>0
    orders=[]; costs=[]; back=[]; dp=np.array([0.])
    for j in np.unique(g):
        ids=np.flatnonzero(g==j); ids=ids[np.argsort(-v[ids],kind='stable')]
        val=np.r_[0.,np.cumsum(v[ids])]; c=np.r_[0,a+b*np.arange(1,len(ids)+1)]
        nxt=np.full(len(dp)+c[-1],-np.inf); take=np.zeros(len(nxt),int)
        for k,(ck,vk) in enumerate(zip(c,val)):
            sl=slice(ck,ck+len(dp)); z=dp+vk; better=z>nxt[sl]; nxt[sl][better]=z[better]; take[sl][better]=k
        orders.append(ids); costs.append(c); back.append(take); dp=nxt
    def choose(budget):
        z=int(np.argmax(dp[:budget+1])); best=dp[z]; chosen=[]
        for ids,c,take in reversed(list(zip(orders,costs,back))):
            k=take[z]; chosen.extend(ids[:k]); z-=c[k]
        assert z==0
        return np.asarray(chosen,int),best
    return dp,choose

def min_cost(dp,need,tol=TOL):
    ids=np.flatnonzero(dp>need+tol)
    return int(ids[0]) if len(ids) else None

def evaluate(order,l,u,d,g,a,b=1):
    L=l.sum(); U=u.sum(); seen=set(); cost=0; k=0
    if L>TOL or U< -TOL: return dict(cost=0,labels=0,opened=0,sign=int(L>TOL)-int(U< -TOL))
    for i in order:
        j=int(g[i]); cost+=b+(a if j not in seen else 0); seen.add(j); k+=1
        L+=d[i]-l[i]; U-=u[i]-d[i]
        if L>TOL or U< -TOL: break
    sign=int(L>TOL)-int(U< -TOL)
    assert sign==0 or sign==np.sign(d.sum())
    return dict(cost=cost,labels=k,opened=len(seen),sign=sign)

def marginal_order(w,g,a,b=1,first=None):
    seen=set(); order=[]; rest=np.ones(len(w),bool)
    if first is not None: rest[:]=False; rest[first]=True
    for phase in range(2 if first is not None else 1):
        while rest.any():
            score=np.where(rest,w/(b+a*~np.isin(g,list(seen))),-1); i=int(score.argmax())
            order.append(i); rest[i]=False; seen.add(int(g[i]))
        rest[:]=True; rest[order]=False
    return np.asarray(order,int)

def witnesses(l,u,g,a,gamma,b=1):
    """Lower bound on deterministic zero-error uniform cost, and exact fixed-plan upper."""
    w=u-l; W=w.sum(); L=l.sum(); U=u.sum(); dp,choose=frontier(w,g,a,b)
    assert L<=-gamma and U>=gamma
    def threshold(theta):
        t=(theta-L)/W
        c=max(t,1-t) if theta==0 else (t if theta>0 else 1-t)
        return W-gamma/c
    lower={str(theta):min_cost(dp,threshold(theta),-TOL) for theta in (0.,gamma,-gamma)}
    upper=min_cost(dp,W-gamma); ids,val=choose(upper)
    assert W-val<gamma-TOL
    return lower,upper,ids

def fractional_lower(l,u,g,a,gamma,rng,alpha=.05,beta=.05,b=1,passes=16):
    """Valid restricted hitting-LP lower bound for arbitrary randomized adaptive policies."""
    w=u-l; W=w.sum(); lam=-l.sum()/W; N=len(w); G=int(g.max()+1); eta=1-alpha-beta
    assert 0<lam<1
    family=set()
    for scale in (lam,1-lam):
        cap=scale*w
        orders=[np.argsort(-cap),np.argsort(cap)]+[rng.permutation(N) for _ in range(passes)]
        for order in orders:
            run=[]; z=0.
            for i in order:
                run.append(int(i)); z+=cap[i]
                if z>=gamma+TOL: family.add(tuple(sorted(run))); run=[]; z=0.
        for j in range(G):
            ids=np.flatnonzero(g==j)
            if cap[ids].sum()>=gamma+TOL: family.add(tuple(ids))
    rows=[]; cols=[]; vals=[]; rhs=[]
    def add(ids,vs,target):
        k=len(rhs); rows.extend([k]*len(ids)); cols.extend(ids); vals.extend(vs); rhs.append(target)
    for i,j in enumerate(g): add([i,N+int(j)],[1,-1],0.)
    for J in sorted(family):
        add(list(J),[-1]*len(J),-eta)
        owners=list(np.unique(g[list(J)])+N); add(owners,[-1]*len(owners),-eta)
    A=coo_matrix((vals,(rows,cols)),shape=(len(rhs),N+G)).tocsr()
    fit=linprog(np.r_[np.full(N,b),np.full(G,a)],A_ub=A,b_ub=rhs,bounds=(0,1),method='highs')
    assert fit.success,fit.message
    # A feasible dual is a certified lower bound. Project numerical multipliers onto sign constraints;
    # account for any dual residual exactly by minimizing the Lagrangian over [0,1]^n.
    lam=np.maximum(0,-fit.ineqlin.marginals); c=np.r_[np.full(N,b),np.full(G,a)]
    dual=float(-lam@np.asarray(rhs)+np.minimum(0,c+A.T@lam).sum())
    return dict(lower=max(0.,dual-1e-8),lp_primal=float(fit.fun),constraints=len(family))
