"""Stage 10: sharp differential-error boxes and fixed-look robust certificates.
Synthetic only. Run with Python 3, NumPy and SciPy.
"""
import numpy as np
from scipy.optimize import linprog


def sharp_box(p, w, fl, fu, sl, su):
    p, w = np.asarray(p), np.asarray(w)
    assert 0 <= fl <= fu < sl <= su <= 1
    lo = np.maximum(0, (w - fu*p)/(su-fu))
    hi = np.minimum(p, (w - fl*p)/(sl-fl))
    if np.any(lo > hi + 1e-12):
        raise ValueError('incompatible observed law and error envelope')
    return lo, hi


def lp_check(seed=20261206, trials=300):
    rng = np.random.default_rng(seed)
    err = 0.
    for _ in range(trials):
        k = int(rng.integers(2, 10))
        p = rng.dirichlet(np.ones(k)); x = p*rng.uniform(0, 1, k)
        fl, fu, sl, su = .03, .18, .75, .97
        w = rng.uniform(fl,fu,k)*(p-x)+rng.uniform(sl,su,k)*x
        lo, hi = sharp_box(p,w,fl,fu,sl,su)
        # Latent variables [P(V=1,D), P(W=1,V=1,D)].
        # Independent LP in the original joint-cell representation.
        I = np.eye(k); Z = np.zeros((k,k))
        A = np.block([[sl*I,-I],[-su*I,I],[-fl*I,I],[fu*I,-I]])
        b = np.r_[np.zeros(2*k),w-fl*p,fu*p-w]
        for _ in range(3):
            c = rng.normal(size=k)
            exact = np.sum(np.where(c>=0,c*hi,c*lo))
            fit = linprog(-np.r_[c,np.zeros(k)], A_ub=A,b_ub=b,
                          bounds=list(zip(np.zeros(k),p))+[(0,None)]*k,method='highs')
            assert fit.success
            err = max(err,abs(exact+fit.fun))
    print(f'LP verification: {trials*3} objectives; max error {err:.3g}')


def mu(p,w,s,f,d):
    x = (w-f*p)/(s-f)
    assert np.all(x>=0) and np.all(x<=p)
    return x.sum(), d@(p-x)/(1-x.sum())


def sim(seed=20261207, reps=10000):
    # Order W=0,D=-1; W=1,D=-1; W=0,D=1; W=1,D=1.
    d = np.array([-1.,-1.,1.,1.]); w = np.array([0.,1.,0.,1.])
    prob = np.array([.11,.19,.31,.39]); m,tol,qmax=.48,.015,.70
    cases={'naive exact flag':[(1.,0.)], 'known good channel':[(.99,.1)],
           'known bad channel':[(.9,.1)], 'unknown channel':[(.9,.1),(.99,.1)]}
    rng=np.random.default_rng(seed)
    for n in [10000,100000,1000000]:
        samples=rng.multinomial(n,prob,size=reps)/n
        row=[]
        for name,vertices in cases.items():
            g=[d]
            for s,f in vertices:
                g.extend([f+qmax*(s-f)-w,
                          s*d-w*d-(m-tol)*(s-w),
                          (m+tol)*(s-w)-s*d+w*d])
            g=np.array(g); h=np.ptp(g,axis=1)*np.sqrt(np.log(len(g)/.05)/(2*n))
            passed=np.all(samples@g.T>h,axis=1)
            row.append(f'{name}: {passed.sum()}/{reps}')
        print(n,' | '.join(row))


if __name__=='__main__':
    lp_check()
    p=np.array([.3,.7]); w=np.array([.19,.39]); d=np.array([-1.,1.])
    for s,f in [(1.,0.),(.99,.1),(.9,.1)]:
        print('channel',s,f,'q, mu0:',mu(p,w,s,f,d))
    for e in [.0,.005,.01,.02,.05]:
        lo,hi=sharp_box(p,w,.1-e,.1+e,.99-e,min(1.,.99+e))
        # Max linearized lower/upper violation and q, exact over the latent box.
        m,t=.48,.015
        a=np.vstack([np.ones(2),d-(m+t),(m-t)-d])
        # q; (mu0-upper)*(1-q); (lower-mu0)*(1-q).
        vals=[hi.sum()]
        for c in a[1:]: vals.append(c@p-np.where(c>=0,c*lo,c*hi).sum())
        print('envelope',e,'max q and scaled structural violations',vals)
    sim()
