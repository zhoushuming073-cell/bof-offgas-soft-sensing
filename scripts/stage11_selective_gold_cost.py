"""Stage 11 synthetic continuous-null design, oracle finite-look benchmark and free-proxy limit.
Requires NumPy/SciPy; run OPENBLAS_NUM_THREADS=1 python scripts/stage11_selective_gold_cost.py.
"""
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.special import xlogy

p=np.array([.11,.19,.31,.39]); d=np.array([-1.,-1.,1.,1.]); s=.99; f=.1
z=(np.array([.19,.39])-f*np.array([.3,.7]))/(s-f)
eta=np.array([(1-s)*z[0],s*z[0],(1-s)*z[1],s*z[1]])/p
P=np.column_stack((p*(1-eta),p*eta)).ravel()
m=.48;t=.10;qmax=.70
h=np.array([np.repeat(d,2),np.tile([qmax,qmax-1],4),np.column_stack((d-m+t,np.zeros(4))).ravel(),np.column_stack((m+t-d,np.zeros(4))).ravel()])
eps=1e-6
print('P=',P,'eta=',eta,'contrasts=',h@P)

def info(Q):
    Q=Q.reshape(4,2); q=Q.sum(1); e=Q[:,1]/q
    return np.r_[np.sum(p*np.log(p/q)), np.sum(xlogy(np.column_stack((1-eta,eta)),np.column_stack((1-eta,eta))/np.column_stack((1-e,e))),axis=1)]

def obj(Q,a):
    x=a[0]; y=a[1:]; q=Q.reshape(4,2).sum(1)
    wt=y[:,None]*P.reshape(4,2)/p[:,None]
    u=x*p-y
    v= -np.sum(u*np.log(q))-np.sum(wt.ravel()*np.log(Q))
    const=np.sum(u*np.log(p))+np.sum(xlogy(wt, P.reshape(4,2)))
    grad=-np.repeat(u/q,2)-wt.ravel()/Q
    return v+const,grad

starts=[]
for hh in h:
    rr=linprog(hh,A_eq=np.ones((1,8)),b_eq=[1],bounds=[(eps,1)]*8,method='highs')
    assert rr.success and hh@rr.x<0
    a0=.5*(rr.x+P)
    if hh@a0>0: a0=.9*rr.x+.1*P
    starts.append(a0)

def oracle(a):
    out=[]
    for j,hh in enumerate(h):
        scale=max(1.,a.sum())
        fun=lambda q:obj(q,a)[0]/scale
        jac=lambda q:obj(q,a)[1]/scale
        con=[{'type':'eq','fun':lambda q:q.sum()-1,'jac':lambda q:np.ones(8)}, {'type':'ineq','fun':lambda q:-hh@q,'jac':lambda q:-hh}]
        fit=minimize(fun,starts[j],jac=jac,bounds=[(eps,1)]*8,constraints=con,method='SLSQP',options={'ftol':1e-13,'maxiter':500})
        Q=fit.x
        if abs(Q.sum()-1)>1e-8 or hh@Q>1e-8 or min(Q)<eps-1e-9: raise RuntimeError(fit)
        if hh@Q>0: Q=(1-1e-8)*Q+1e-8*starts[j] if hh@starts[j]<0 else Q
        val,g=obj(Q,a)
        lo=linprog(g,A_ub=hh[None,:],b_ub=[0],A_eq=np.ones((1,8)),b_eq=[1],bounds=[(eps,1)]*8,method='highs')
        assert lo.success
        out.append((val+lo.fun-g@Q,val,Q))
    return out

def solve(c0,mode='selective',tol=3e-4):
    c=np.r_[c0,np.ones(4)]
    A=np.column_stack((-p,np.eye(4)))
    E=[]
    if mode=='full': E=A.copy()
    elif mode=='random':
        E=np.zeros((3,5))
        for i in range(3): E[i,i+2]=1/p[i+1]; E[i,1]=-1/p[0]
    elif mode=='proxy': E=np.column_stack((np.zeros(4),np.eye(4)))
    E=np.array(E) if len(E) else None
    cuts=[info(q) for q in starts]
    for it in range(150):
        fit=linprog(c,A_ub=np.vstack((A,-np.array(cuts))),b_ub=np.r_[np.zeros(4),-np.ones(len(cuts))],A_eq=E,b_eq=np.zeros(len(E)) if E is not None else None,bounds=[(0,None)]*5,method='highs')
        if not fit.success: return None
        a=fit.x; checks=oracle(a); low=min(v[0] for v in checks); high=min(v[1] for v in checks)
        if low>0 and 1/low-1<=tol:
            return dict(costlo=fit.fun,costhi=fit.fun/low,r=a[1:]/(a[0]*p),n=a[0],low=low,high=high,it=it+1,contrasts=[(v[0],v[1]) for v in checks])
        cuts.extend(info(v[2]) for v in checks if v[1]<1+1e-6)
    raise RuntimeError((mode,c0,it,low,high))

def single_fiber_radius(hh, costs=np.ones(4)):
    from scipy.optimize import brentq
    aa=hh.reshape(4,2)
    b=p*aa[:,0]; v=p*(aa[:,1]-aa[:,0]); lo=eps/p; hi=1-lo
    extreme=np.where(v>=0,lo,hi)
    if b.sum()+v@extreme>0: return np.inf
    def k(u,e): return float(xlogy(e,e/u)+xlogy(1-e,(1-e)/(1-u)))
    def worst(rho):
        u=[]
        for i,e in enumerate(eta):
            edge=extreme[i]; target=rho*costs[i]
            if k(edge,e)<=target: u.append(edge)
            elif target==0: u.append(e)
            else: u.append(brentq(lambda z:k(z,e)-target,min(edge,e),max(edge,e)))
        return b.sum()+v@u
    upper=1.
    while worst(upper)>0: upper*=2
    return brentq(worst,0.,upper)

def finite_check_fast():
    from itertools import combinations
    v0=eps*np.ones((8,8))+(1-8*eps)*np.eye(8)
    verts=[]
    for hh in h:
        g=v0@hh; v=[v0[i] for i in range(8) if g[i]<=0]
        for i,j in combinations(range(8),2):
            if g[i]*g[j]<0:
                a=g[j]/(g[j]-g[i]); v.append(a*v0[i]+(1-a)*v0[j])
        verts.append(np.array(v))
    design={mode:solve(.2,mode) for mode in ['selective','random','full']}
    a=design['selective']; rr=a['r']; y=a['n']*p*rr
    Q=oracle(np.r_[a['n'],y])[2][2]; Q=(1-1e-6)*Q+1e-6*starts[2]
    fit_starts=[v[2] for v in oracle(np.r_[1.,p])]
    def score(counts):
        n=counts.sum(); u=counts[:,0]/n; v=counts[:,1:].ravel()/n
        const=u@np.log(p)+v@np.log(P)
        def fg(q):
            m=q.reshape(4,2).sum(1)
            return const-u@np.log(m)-v@np.log(q), -np.repeat(u/m,2)-v/q
        lower=[]
        for hh,z0,vs in zip(h,fit_starts,verts):
            fit=minimize(lambda q:fg(q)[0],z0,jac=lambda q:fg(q)[1],bounds=[(eps,1)]*8,constraints=[{'type':'eq','fun':lambda q:q.sum()-1,'jac':lambda q:np.ones(8)},{'type':'ineq','fun':lambda q:-hh@q,'jac':lambda q:-hh}],method='SLSQP',options={'ftol':1e-11,'maxiter':100})
            val,g=fg(fit.x); lower.append(n*(val-g@fit.x+(vs@g).min()))
        return min(lower)
    rng=np.random.default_rng(20261208)
    for budget in [1000,3000]:
        for mode,a in design.items():
            r=a['r']; n=int(budget/(.2+p@r))
            for label,law in [('good',P),('null',Q)]:
                q=law.reshape(4,2).sum(1); probs=np.column_stack((q*(1-r),law.reshape(4,2)*r[:,None])).ravel(); probs/=probs.sum()
                samples=rng.multinomial(n,probs,size=100).reshape(100,4,3)
                scores=np.array([score(x) for x in samples]); costs=.2*n+samples[:,:,1:].sum((1,2))
                print('finite',budget,mode,label,n,int((scores>=np.log(20)).sum()),100,round(costs.mean(),2),flush=True)

def free_proxy():
    lo=eps/p; hi=1-lo; bounds=list(zip(lo,hi)); constraints=[]
    for hh in h:
        aa=hh.reshape(4,2); b=p@aa[:,0]; v=p*(aa[:,1]-aa[:,0]); edge=np.where(v>=0,lo,hi)
        if b+v@edge<=0: constraints.append((b,v,edge))
    def k(z): return eta*np.log(eta/z)+(1-eta)*np.log((1-eta)/(1-z))
    cuts=[k(edge) for b,v,edge in constraints]
    for it in range(150):
        fit=linprog(np.ones(4),A_ub=-np.array(cuts),b_ub=-np.ones(len(cuts)),bounds=[(0,None)]*4,method='highs')
        assert fit.success
        y=fit.x; lows=[]
        for b,v,edge in constraints:
            con={'type':'ineq','fun':lambda z:-b-v@z,'jac':lambda z:-v}
            scale=max(1,y.sum())
            res=minimize(lambda z:y@k(z)/scale,(eta+edge)/2,jac=lambda z:y*(z-eta)/(z*(1-z))/scale,bounds=bounds,constraints=[con],method='SLSQP',options={'ftol':1e-13,'maxiter':300})
            z=res.x
            if b+v@z>0:
                frac=(b+v@z)/((b+v@z)-(b+v@edge))+1e-10; z=(1-frac)*z+frac*edge
            val=y@k(z); g=y*(z-eta)/(z*(1-z)); lr=linprog(g,A_ub=v[None,:],b_ub=[-b],bounds=bounds,method='highs'); assert lr.success
            lows.append(val-g@z+lr.fun)
            if val<1+1e-6: cuts.append(k(z))
        low=min(lows)
        if low>0 and 1/low-1<=3e-4:
            print('full free-proxy coefficient bounds',fit.fun,fit.fun/low,'gold allocation',y,'iterations',it+1); return
    raise RuntimeError('free-proxy convergence')

if __name__=='__main__':
    import warnings
    warnings.filterwarnings('ignore',message='Values in x were outside bounds')
    for c0 in [.05,.2,1.]:
        for mode in ['selective','random','full']:
            print(c0,mode,solve(c0,mode),flush=True)
    Q=np.column_stack((p*(1-np.array([.1,.9,.7,.9])),p*np.array([.1,.9,.7,.9]))).ravel()
    print('proxy twin',h@Q,info(Q))
    print('single-null free-proxy rates:',[single_fiber_radius(hh) for hh in h])
    finite_check_fast()
    free_proxy()
