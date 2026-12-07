from itertools import product
import numpy as np
from certify import frontier,min_cost,witnesses,fractional_lower,evaluate

def test():
    rng=np.random.default_rng(20261208); dp_checks=0; pair_checks=0; max_error=0.
    for _ in range(500):
        N=int(rng.integers(2,11)); G=int(rng.integers(1,N+1)); g=np.r_[np.arange(G),rng.integers(G,size=N-G)]; w=rng.uniform(.01,1,N); a=int(rng.integers(0,21)); b=int(rng.integers(1,6)); dp,choose=frontier(w,g,a,b)
        brute=np.full(len(dp),-np.inf)
        for mask in product((False,True),repeat=N):
            ids=np.flatnonzero(mask); cost=a*len(set(g[ids]))+b*len(ids); brute[cost]=max(brute[cost],w[ids].sum())
        assert np.array_equal(np.isfinite(dp),np.isfinite(brute)); q=np.isfinite(dp); max_error=max(max_error,float(np.max(np.abs(dp[q]-brute[q])))); assert np.allclose(dp[q],brute[q],rtol=0,atol=1e-10)
        budget=int(rng.integers(len(dp))); ids,val=choose(budget); assert a*len(set(g[ids]))+b*len(ids)<=budget and abs(w[ids].sum()-val)<1e-10; dp_checks+=1
        # Construct observationally identical null/positive pairs for every feasible omitted width tested.
        l=-rng.uniform(.2,.8)*w; u=l+w; W=w.sum(); L=l.sum(); U=u.sum(); gamma=min(-L,U)*.4
        for mask in product((False,True),repeat=N):
            q=np.asarray(mask); rem=w[~q].sum()
            if rem<gamma: continue
            # null and +gamma share all queried values; choose common queried aggregate in intersection.
            ls=l[q].sum(); us=u[q].sum(); lo=l[~q].sum(); hi=u[~q].sum(); x=max(ls,gamma-hi); assert x<=min(us,-lo)+1e-10
            base=l.copy();
            if w[q].sum()>0: base[q]+=w[q]*(x-ls)/w[q].sum()
            base[~q]+=w[~q]*(-x-lo)/rem; alt=base.copy(); alt[~q]+=w[~q]*gamma/rem
            assert np.all(base>=l-1e-10) and np.all(base<=u+1e-10) and np.all(alt>=l-1e-10) and np.all(alt<=u+1e-10)
            assert abs(base.sum())<1e-10 and abs(alt.sum()-gamma)<1e-10 and np.array_equal(base[q],alt[q]); pair_checks+=1
        low,cap,ids=witnesses(l,u,g,a,gamma,b); assert max(low.values())<=cap
        # Feasible separated worlds, exact completion never false-certifies, fixed plan succeeds.
        for theta in (-gamma,0.,gamma):
            d=l+(theta-L)/W*w; result=evaluate(ids,l,u,d,g,a,b); assert result['sign']==np.sign(theta)
    print('dp_cases',dp_checks,'pair_cases',pair_checks,'max_dp_error',max_error)
if __name__=='__main__':test()
