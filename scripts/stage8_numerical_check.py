"""Independent check of KL projection and sampled-design LP gap, plus exact e-factor expectation."""
import numpy as np
from scipy.optimize import minimize,linprog
from scipy.special import rel_entr
from stage8_efficiency import A,H,W,EPS,proj,exact_design,mininfo,factors,FLOOR
rng=np.random.default_rng(80261)
def kl(p,q):return rel_entr(p,q)+rel_entr(1-p,1-q)
maxerr=0.;maxgap=0.;maxnorm=0.;maxviol=0.;minprob=1.;solves=0;fail=0
for i in range(120):
    p=rng.uniform(0,1,3);x=rng.dirichlet(np.ones(3));m=int(rng.integers(len(H)));a=A[m];h=H[m]
    q,lb,ub=proj(p,x,a,h)
    res=minimize(lambda q:x@kl(p,q),np.full(3,EPS),jac=lambda q:x*(q-p)/(q*(1-q)),bounds=[(EPS,1-EPS)]*3,constraints=[{'type':'ineq','fun':lambda q:h-a@q,'jac':lambda q:-a}],method='SLSQP',options={'ftol':1e-12,'maxiter':500})
    if not res.success:fail+=1
    else:maxerr=max(maxerr,abs(ub-res.fun));maxviol=max(maxviol,lb-res.fun,a@q-h)
    p=np.clip(p,EPS,1-EPS);l1,l0=factors(p,x,a,h);e1,e0=np.exp(l1),np.exp(l0)
    opt=linprog(-x*(e1-e0),A_ub=[a],b_ub=[h],bounds=[(EPS,1-EPS)]*3,method='highs');assert opt.success
    maxnorm=max(maxnorm,x@e0-opt.fun)
    if W@p<.5:p=1-p
    if np.min(A@p-H)>1e-6:
        d,g,it=exact_design(p);l,u,cut=mininfo(p,d);maxgap=max(maxgap,g);minprob=min(minprob,d.min());solves+=1
print('projection cases',120,'SLSQP failures',fail,'max abs objective diff',maxerr,'max lower violation or feasibility violation',maxviol)
print('max conditional expectation after normalization',maxnorm)
print('design solves',solves,'max reported rel gap',maxgap,'min probability',minprob)
