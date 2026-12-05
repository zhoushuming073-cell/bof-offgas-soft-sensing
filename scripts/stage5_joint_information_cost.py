"""Stage 5 numerical example: KL-constrained joint certification information cost.

Run: python scripts/stage5_joint_information_cost.py
Dependencies: NumPy, SciPy. No external data. The result is an instance-wise
asymptotic cost coefficient, NOT a measured label budget or global minimax value.
"""
import numpy as np
from scipy.optimize import linprog, brentq
from scipy.special import rel_entr

w = np.array([.1, .2, .7])
p = np.array([.595, .51, .505])
c = np.ones(3)
eps = .05
l = np.array([.28, .47, .475])
u = np.array([.72, .53, .525])
b = -.5

def kl(p, q):
    return rel_entr(p,q) + rel_entr(1-p,1-q)

# The nominal box is [.3,.7] x [.49,.51] x [.495,.505].
# The structure failure boundary uses a .02 tolerance on each coordinate.
a = np.minimum(kl(p,l),kl(p,u))

def null_min(x):
    """Least favourable q under sign null w@q <= .5 for this example.
    x is strictly positive. KKT: x_j(q_j-p_j)/(q_j(1-q_j)) + lambda w_j=0.
    """
    assert np.all(x>0)
    def q_at(lam):
        q = []
        for j in range(3):
            def f(qj):
                return (qj-p[j])/(qj*(1-qj))+lam*w[j]/x[j]
            q.append(eps if f(eps)>=0 else brentq(f,eps,p[j],xtol=1e-14))
        return np.array(q)
    hi=1.
    while w@q_at(hi)>.5:
        hi*=2
    lam=brentq(lambda v:w@q_at(v)-.5,1e-15,hi,xtol=1e-13)
    q=q_at(lam)
    return x@kl(p,q),q

def common_kl(t):
    return np.array([eps if kl(pj,eps)<=t else
                     brentq(lambda q:kl(pj,q)-t,eps,pj,xtol=1e-14)
                     for pj in p])

def main():
    t=brentq(lambda t:w@common_kl(t)-.5,1e-15,1,xtol=1e-14)
    q=common_kl(t)
    xsign=w/((p-q)/(q*(1-q)))
    xsign=xsign/(xsign@kl(p,q))
    cuts=[kl(p,q)]
    for i in range(200):
        r=linprog(c,A_ub=-np.array(cuts),b_ub=-np.ones(len(cuts)),
                  bounds=[(1/aj,None) for aj in a],method="highs")
        assert r.success
        x=r.x
        val,qj=null_min(x)
        if val>=1-1e-7:
            break
        cuts.append(kl(p,qj))
    # Finite cut LP is a relaxation; scaling enforces the inner sign constraint.
    upper=x/max(min(val,1),1e-15)
    lower_cost=c@x
    upper_cost=c@upper
    print("delta",b+w@p)
    print("audit KL",a,"audit allocation",1/a,"audit coefficient",c@(1/a))
    print("sign-only q",q,"allocation",xsign,"coefficient",c@xsign)
    print("sign constraint",null_min(xsign)[0])
    print("trusted-box sign-only coefficient",1/kl(.595,.555))
    print("joint relaxed allocation",x,"inner value",val,"iterations",i+1)
    print("joint numeric cost bracket",lower_cost,upper_cost)
    print("joint feasible allocation",upper,"audit constraints",upper*a)
    print("reuse fraction",1-upper_cost/(c@xsign+c@(1/a)))

if __name__=="__main__":
    main()
