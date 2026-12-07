"""Fixed-panel sensitivity criterion; target outcomes are not inputs."""
import numpy as np
from scipy.optimize import minimize_scalar


def evaluate(b, f, g, weights, eps, margin=0.):
    b, f, g, w = map(lambda x: np.asarray(x, dtype=float), (b, f, g, weights))
    if b.ndim != 1 or b.shape != f.shape or b.shape != g.shape or b.shape != w.shape or not b.size:
        raise ValueError('same nonempty 1D panel required')
    if not all(np.isfinite(x).all() for x in (b,f,g,w)) or np.any(w < 0) or not np.isclose(w.sum(),1,rtol=0,atol=1e-12) or not np.isfinite([eps,margin]).all() or min(eps,margin)<0:
        raise ValueError('invalid weights or inputs')
    w=w/w.sum()
    h=f-b; p=float(w@(2*(g-b)*h-h*h)); q=float(w@(h*h)); s=2*np.sqrt(q)
    lo,hi=p-eps*s,p+eps*s
    # positive and negative practical margins are symmetric here
    label='retain' if lo>margin else 'reverse' if hi<-margin else 'unknown'
    radius=max(0.,abs(p)-margin)/s if s>0 else 0.
    return dict(p=p,q=q,lo=lo,hi=hi,decision=label,radius=radius,h=h)


def joint(a,b,weights,eps,margin=0.):
    """Oriented event a retained, b reversed. Shared target residual; exact formula,
    numerical convex 1D optimization for possibility, not a certified floating sign.
    """
    w=np.asarray(weights,float); w=w/w.sum()
    v1=2*np.sqrt(w)*a['h']; v2=-2*np.sqrt(w)*b['h']
    m1=a['p']-margin; m2=-b['p']-margin
    def obj(t):return t*m1+(1-t)*m2+eps*np.linalg.norm(t*v1+(1-t)*v2)
    # endpoints and nonsmooth zero-norm point included
    d=v1-v2; den=d@d
    ts=[0.,1.]
    if den>0:ts.append(float(np.clip(-v2@d/den,0,1)))
    opt=minimize_scalar(obj,bounds=(0,1),method='bounded',options={'xatol':1e-12})
    if not opt.success:raise RuntimeError(opt.message)
    ts.append(opt.x)
    vals=[obj(t) for t in ts]; i=int(np.argmin(vals))
    # dual candidate is an upper bound; only negative (with tolerance) rules out possibility.
    # a positive approximate upper bound alone never proves possibility.
    robust=min(m1-eps*np.linalg.norm(v1),m2-eps*np.linalg.norm(v2))
    # Any feasible residual supplies a primal lower bound, including at a kink.
    candidates=[np.zeros_like(v1)]
    for v in (v1,v2,ts[i]*v1+(1-ts[i])*v2):
        nv=np.linalg.norm(v)
        if nv>0:candidates.append(eps*v/nv)
    if den>0:
        x=(m2-m1)*d/den
        if np.linalg.norm(x)<=eps:candidates.append(x)
    low=max(min(m1+v1@x,m2+v2@x) for x in candidates)
    return dict(robust_margin=float(robust),possible_margin_lower=float(low),
                possible_margin_upper=float(vals[i]),t=float(ts[i]))


def self_test():
    rng=np.random.default_rng(20261208); err=0.; checks=0; gap=0.
    for _ in range(1000):
        w=rng.random(9);w/=w.sum();b,f,g=rng.normal(size=(3,9));eps=rng.uniform(0,2)
        a=evaluate(b,f,g,w,eps); h=a['h']; q=a['q']
        for sign,key in [(-1,'lo'),(1,'hi')]:
            y=g+sign*eps*h/np.sqrt(q)
            true=w@((y-b)**2-(y-f)**2)
            err=max(err,abs(true-a[key])); checks+=1
        other=evaluate(b,rng.normal(size=9),g,w,eps); j=joint(a,other,w,eps)
        gap=max(gap,j['possible_margin_upper']-j['possible_margin_lower'])
        assert j['possible_margin_lower']<=j['possible_margin_upper']+1e-10
        for _ in range(20):
            r=rng.normal(size=9);r*=eps*rng.random()/np.sqrt(w@(r*r));y=g+r
            ga=w@((y-b)**2-(y-f)**2);gb=other['p']+2*w@(r*other['h'])
            mn=min(ga,-gb)
            assert mn>=j['robust_margin']-1e-10 and mn<=j['possible_margin_upper']+1e-10
            checks+=1
    # same correction, same baseline, same reference: opposite signs jointly impossible
    w=np.ones(2)/2; a=evaluate(np.zeros(2),np.ones(2),np.ones(2)/2,w,1)
    j=joint(a,a,w,1);assert abs(j['possible_margin_upper'])<1e-10
    assert a['lo']<0<a['hi']
    # simple exact synthetic Stage 3 worlds: g=z, eps=.1 and .5
    z=np.array([-1.,1.]);
    for eps in [.1,.5]:
        a=evaluate(0*z,.5*z,z,w,eps);b=evaluate(0*z,1.5*z,z,w,eps)
        print('two-world',eps,[(round(x['lo'],4),round(x['hi'],4),x['decision']) for x in (a,b)],joint(a,b,w,eps))
    print('checks',checks,'max endpoint error',err,'max numerical primal-dual gap',gap)
    assert err<1e-10
if __name__=='__main__':self_test()
