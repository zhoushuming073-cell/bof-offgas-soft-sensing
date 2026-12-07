"""Finite empirical target. Labels enter the replay only via the sampled row."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from sklearn.cross_decomposition import PLSRegression
sys.path.insert(0,'experiments/external_validation_round1')
import run_zenodo_transfer as ext
OUT=Path('results/revision')
def fit(path):
    ext.ZIP=path
    (x,y,_),(u,v,_)=ext.load_data()
    def snv(a):return (a-a.mean(1,keepdims=True))/(a.std(1,keepdims=True)+1e-9)
    def avg(a,t):return ext.avg(t,a,ext.groups(t))[1].ravel()
    def predict(A,B,k):
        m=PLSRegression(n_components=k).fit(A,y)
        return [np.clip(avg(m.predict(a)[:,1],t)/10,0,1) for a,t in [(A,y),(B,v)]]
    _,b=predict(x,u,40); fs,f=predict(snv(x),snv(u),20)
    ys=avg(y[:,1],y)/10; yt=avg(v[:,1],v)/10
    assert len(yt)==303 and np.all((0<=yt)&(yt<=1)) and (np.bincount(ext.groups(v))==10).all()
    # Empirical source cell means and simultaneous, empirical-support residual radii.
    bins=np.linspace(0,1,11)[1:-1]; js=np.digitize(fs,bins); jt=np.digitize(f,bins)
    mu=np.full(len(f),.5); delta=np.ones(len(f))
    for j in range(10):
        z=ys[js==j]
        if len(z):mu[jt==j]=z.mean();delta[jt==j]=abs(z-z.mean()).max()
    return b,f,mu,delta,yt
def plan(b,f,mu,delta,eta,c,gamma):
    h=f-b; m=(f+b)/2; j=np.empty(len(b),int)
    for k,ix in enumerate(np.array_split(np.argsort(abs(h),kind='stable'),3)):j[ix]=k
    def D(y):return 2*h*(y-m)
    l,u=sorted_pair(D(0),D(1)); a,z=sorted_pair(D(np.maximum(0,mu-delta-eta)),D(np.minimum(1,mu+delta+eta)))
    def agg(x,fn=np.mean):return np.array([fn(x[j==k]) for k in range(3)])
    pi=np.bincount(j)/len(j); r=agg(u,np.max)-agg(l,np.min);s=agg(z-a)/2; center=agg(a+z)/2
    w=pi*r
    F=lambda t:pi@np.minimum(s,t*r*np.sqrt(c))
    assert F(100)>gamma/2
    root=brentq(lambda t:F(t)-gamma/2,0,100,xtol=1e-14)
    I=s>root*r*np.sqrt(c); B=pi[~I]@s[~I]
    assert abs(F(root)-gamma/2)<1e-10 and 2*B<gamma
    return j,pi,r,s,center,I,root,B,l,u
def sorted_pair(a,b):return np.minimum(a,b),np.maximum(a,b)
def replay(D,ctrl,plan,c,kind,method,gamma,rep=1000,seed=72):
    j,pi,r,s,center,I,root,B,l,u=plan
    if method=='uniform':I=np.ones(3,bool);B=0.
    rng=np.random.default_rng(seed)
    # Probability per remaining unit; identical permutations for H and betting.
    rate=np.where(I,1. if method=='uniform' else r/np.sqrt(c),0.)
    ix=np.where(I[j])[0]; N=len(D); n=len(ix); wor=kind=='shuffle'
    prob=rate[j[ix]]; prob/=prob.sum()
    if wor:
        order=ix[np.argsort(rng.exponential(size=(rep,n))/prob,axis=1)]
        norm=np.cumsum(rate[j[order]][:,::-1],axis=1)[:,::-1]
        factor=norm/rate[j[order]]/N
    else:
        order=rng.choice(ix,size=(rep,N),p=prob)
        factor=rate[j[ix]].sum()/rate[j[order]]/N
    a0=pi[~I]@center[~I]+ctrl[ix].sum()/N
    L=((l[ix]-ctrl[ix])/(N*prob)).min(); U=((u[ix]-ctrl[ix])/(N*prob)).max()
    R=U-L
    wealth=np.zeros((rep,2)); V=np.full((rep,2),R**2); sign=np.array([1.,-1.])
    dec=np.zeros(rep,int); stop=np.full(rep,order.shape[1]); past=np.zeros(rep)
    low=np.full(rep,l[ix].sum()/N); high=np.full(rep,u[ix].sum()/N)
    offset=pi[~I]@center[~I]
    for t,k in enumerate(order.T,1):
        pred=a0+past
        z=pred+factor[:,t-1]*(D[k]-ctrl[k])
        score=z[:,None]*sign-B
        if method=='static':
            lam=4*gamma/R**2
            wealth+=lam*score-lam**2*R**2/8
        else:
            floor=pred[:,None]*sign+np.array([L,-U])-B
            lam=np.minimum(.9/np.maximum(-floor,1e-12),np.sqrt(2*np.log(40)/V))
            assert np.min(1+lam*score)>0
            wealth+=np.log1p(lam*score);V+=score**2
        if wor:
            past+=(D[k]-ctrl[k])/N
            low+=(D[k]-l[k])/N;high+=(D[k]-u[k])/N
        hit=(wealth>=np.log(40))
        if wor:hit|=np.column_stack([offset+low-B>1e-12,offset+high+B< -1e-12])
        choose=(dec==0)&hit.any(1)
        dec[choose]=np.where(hit[choose,0],1,-1);stop[choose]=t
        if np.all(dec):break
    cost=np.cumsum(c[j[order]],axis=1)[np.arange(rep),stop-1]
    return dict(mean_n=stop.mean(),median_n=np.median(stop),p90=np.quantile(stop,.9),mean_cost=cost.mean(),
                correct=np.mean(dec*np.sign(D.mean())>0),wrong=np.mean((dec!=0)&(dec!=np.sign(D.mean()))),abstain=np.mean(dec==0),rep=rep)
def main(path):
    b,f,mu,delta,y=fit(path); h=f-b;D=(y-b)**2-(y-f)**2
    print('truth',D.mean(),'residual',np.median(delta),flush=True)
    rows=[]; strata=[]
    for eta in [.2,.4,1.]:
        for label,c in [('equal',np.ones(3)),('moderate',np.array([4.,2.,1.])),('priced',np.array([64.,2.,1.]))]:
            for gamma in [.04,.08]:
                P=plan(b,f,mu,delta,eta,c,gamma)
                j,pi,r,s,center,I,root,B,l,u=P
                truth=np.array([D[j==i].mean() for i in range(3)])
                for i in range(3):
                    strata.append([eta,label,gamma,i+1,c[i],pi[i],r[i],s[i],center[i],truth[i],I[i],root,B])
                for kind in ['shuffle','bootstrap']:
                    for method in ['uniform','static','bet']:
                        rows.append(dict(eta=eta,cost=label,gamma=gamma,kind=kind,method=method,active=('123' if method=='uniform' else ''.join(str(i+1) for i in np.where(I)[0])),B=(0 if method=='uniform' else B),
                        point_misses=int((abs(y-mu)>delta+eta+1e-12).sum()),box_ok=bool(np.all(abs(truth-center)<=s+1e-12)),truth=D.mean(),**replay(D,h*h,P,c,kind,method,gamma)))
    a=pd.DataFrame(rows);a.to_csv(OUT/'zenodo.csv',index=False)
    pd.DataFrame(strata,columns='eta cost gamma j c pi r s center truth active root B'.split()).to_csv(OUT/'strata.csv',index=False)
    pd.DataFrame(dict(id=np.arange(len(j)),stratum=j+1,b=b,f=f,mu=mu,delta=delta,D=D)).to_csv(OUT/'conditions.csv',index=False)
    print(a.query("eta==1 and gamma==0.08").to_string(index=False))
if __name__=='__main__':main(sys.argv[1])
