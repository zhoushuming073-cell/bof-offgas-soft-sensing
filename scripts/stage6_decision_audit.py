"""Stage 6: decision-relevant audit, finite-cut LP, exact inner KL projections.
Usage: python stage6_decision_audit.py. Dependencies: numpy, scipy.
Synthetic example only; values are numerical asymptotic coefficients.
"""
import itertools
import numpy as np
from scipy.optimize import brentq, linprog
from scipy.special import rel_entr

EPS = .05
W = np.array([.1,.2,.7])
C = np.ones(3)
P = np.array([.595,.51,.505])
LO = np.array([.3,.49,.495])
HI = np.array([.7,.51,.505])
B = -.5

def kl(p,q):
    return rel_entr(p,q)+rel_entr(1-p,1-q)

def project(p,x,a,h,eps=EPS):
    """min_x KL over a@q<=h, a>=0; return (value,q) or None if empty."""
    a=np.asarray(a); x=np.asarray(x); p=np.asarray(p)
    active=a>0
    if a.sum()*eps>h+1e-13: return None
    q=p.copy(); q[active & (x==0)]=eps
    if a@q<=h+1e-14: return float(x@kl(p,q)),q
    if abs(a.sum()*eps-h)<1e-13:
        q[active]=eps
        return float(x@kl(p,q)),q
    def at(lam):
        y=q.copy()
        for j in np.flatnonzero(active & (x>0)):
            def f(v): return (v-p[j])/(v*(1-v))+lam*a[j]/x[j]
            y[j]=eps if f(eps)>=0 else brentq(f,eps,p[j],xtol=1e-14)
        return y
    hi=1.
    while a@at(hi)>h: hi*=2
    lam=brentq(lambda t:a@at(t)-h,0,hi,xtol=1e-13)
    q=at(lam)
    return float(x@kl(p,q)),q

def audit_sets(w,lo,kappa):
    for bits in itertools.product((0,1),repeat=len(w)):
        a=w*np.array(bits)
        if a.any() and a@lo-kappa>=EPS*a.sum()-1e-13:
            yield a,float(a@lo-kappa)

def solve(p,w,c,lo,kappa=None,full=False,tol=1e-8):
    constraints=[(w,-B)]
    if kappa is not None: constraints+=list(audit_sets(w,lo,kappa))
    cuts=[]
    for a,h in constraints:
        ans=project(p,np.ones(len(p)),a,h)
        if ans is not None: cuts.append(kl(p,ans[1]))
    bounds=[(0,None)]*len(p)
    if full:
        aa=np.minimum(kl(p,LO-.02),kl(p,HI+.02))
        bounds=[(1/v,None) for v in aa]
    for i in range(1000):
        lp=linprog(c,A_ub=-np.array(cuts),b_ub=-np.ones(len(cuts)),bounds=bounds,method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not lp.success: raise RuntimeError(lp.message)
        x=np.maximum(lp.x,0)
        inner=[project(p,x,a,h) for a,h in constraints]
        valid=[r for r in inner if r is not None]
        v=min(t[0] for t in valid)
        if v>=1-tol: break
        cuts.extend(kl(p,q) for value,q in valid if value<1-tol)
    else: raise RuntimeError('cutting plane failed to converge')
    scale=max(1,1/v); upper=x*scale
    return float(c@x),float(c@upper),upper,i+1,v

def harm(p,w,lo,kappa):
    """Minimal weighted downward displacement to directional audit null."""
    v=w*np.maximum(lo-p,0); gap=kappa-v.sum()
    if gap<=0:return 0.
    cap=w*np.maximum(lo-EPS,0)-v
    slack=w*np.maximum(p-lo,0)
    best=np.inf
    for bits in itertools.product((0,1),repeat=len(w)):
        s=np.array(bits,dtype=bool)
        if cap[s].sum()>=gap-1e-13: best=min(best,slack[s].sum())
    return gap+best

def verify_harm():
    rng=np.random.default_rng(20261206); worst=0.; checked=0
    for _ in range(200):
        k=int(rng.integers(2,7)); w=rng.dirichlet(np.ones(k)); lo=rng.uniform(.1,.7,k); p=rng.uniform(.05,.95,k)
        base=w@np.maximum(lo-p,0); top=w@np.maximum(lo-EPS,0)
        if top-base<1e-10: continue
        kap=base+rng.uniform(.05,.95)*(top-base)
        best=np.inf
        for a,h in audit_sets(w,lo,kap):
            lp=linprog(-w,A_ub=[a],b_ub=[h],bounds=list(zip(np.full(k,EPS),p)),method='highs')
            if lp.success: best=min(best,w@p+lp.fun)
        test=harm(p,w,lo,kap)
        worst=max(worst,abs(best-test));checked+=1
    print('independent LP check',checked,'max abs error',worst)

if __name__=='__main__':
    print('p',P,'delta',B+W@P)
    print('risk only',solve(P,W,C,LO))
    print('full audit',solve(P,W,C,LO,full=True))
    for k in [.001,.003,.005,.008,.01,.015,.02]:
        print('kappa',k,'harm',harm(P,W,LO,k),'joint',solve(P,W,C,LO,kappa=k))
    p=np.array([.595,.55,.505])
    print('favourable violation',p,'delta',B+W@p,'V+',W@np.maximum(LO-p,0),'risk',solve(p,W,C,LO),'decision',solve(p,W,C,LO,kappa=.02))
    verify_harm()
