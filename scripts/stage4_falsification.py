"""Stage 4 exploratory falsification. Usage: python stage4_falsification.py path/to/flame.zip."""
import numpy as np
from math import log,sqrt
from scipy.io import loadmat
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import train_test_split
import zipfile,io,sys

def stress():
    rng=np.random.default_rng(20261206); A=.1; B=.0055; N=4612; delta=.025; lam=sqrt(8*log(1/delta)/N); b=log(1/delta)
    def run(p,block,rep=10000):
        pos=np.zeros(rep); neg=np.zeros(rep); out=np.zeros(rep,dtype=int); stop=np.full(rep,N); active=np.ones(rep,dtype=bool)
        for i in range(1,N+1):
            if (i-1)%block==0: x=rng.binomial(1,p,rep)-.5
            pos+=lam*(x-B/A)-lam**2/8; neg+=lam*(-x-B/A)-lam**2/8
            a=active&(pos>=b); z=active&(neg>=b); out[a]=1;out[z]=-1;stop[a|z]=i;active[a|z]=False
            if not active.any():break
        return [int((out==-1).sum()),int((out==0).sum()),int((out==1).sum()),float(stop.mean())]
    for name,p,block in [('valid_null_iid',.555,1),('valid_null_repeat10',.555,10),('valid_null_repeat50',.555,50),('invalid_box_negative_truth',.595,1)]:
        print(name,run(p,block))
    print('correct_block_unit',run(.555,1))

def flame(path):
    with zipfile.ZipFile(path) as z:
        data=[]
        for name in sorted(n for n in z.namelist() if 'ALLSPECTRA' in n):
            d=loadmat(io.BytesIO(z.read(name))); X=np.stack([v.ravel() for v in next(v for k,v in d.items() if k.startswith('new_DATA')).ravel()]); P=np.stack([v.ravel() for v in next(v for k,v in d.items() if k.startswith('new_PROP')).ravel()]); C,idx=np.unique(P,axis=0,return_inverse=True);data.append((X,P,C,idx))
    X,P,C,i=data[0]; Xt,Pt,Ct,it=data[1]; assert np.array_equal(C,Ct)
    tr,te=train_test_split(np.arange(len(C)),test_size=.3,random_state=2026); trm=np.isin(i,tr); sm=np.isin(i,te); tm=np.isin(it,te)
    low,high=P[trm,2].min(),P[trm,2].max(); norm=lambda y:(y-low)/(high-low)
    y=norm(P[:,2]); yt=norm(Pt[:,2]); ds=[];dt=[];ms=[];mt=[]
    for k in (512,1024):
        model=make_pipeline(StandardScaler(),Ridge(alpha=100.0));model.fit(X[trm,:k],y[trm]); ds.append((y[sm]-np.clip(model.predict(X[sm,:k]),0,1))**2);dt.append((yt[tm]-np.clip(model.predict(Xt[tm,:k]),0,1))**2)
    for g in sorted(te):
        ms.append(np.mean((ds[0]-ds[1])[i[sm]==g]));mt.append(np.mean((dt[0]-dt[1])[it[tm]==g]))
    ms,mt=np.array(ms),np.array(mt); print('flame groups',len(tr),len(te),'y norm bounds',low,high,'target out of range',int(((yt[tm]<0)|(yt[tm]>1)).sum()));print('source mse',*[float(x.mean()) for x in ds],'target mse',*[float(x.mean()) for x in dt]);print('gains',ms.mean(),mt.mean(),'sign reversals',int((ms*mt<0).sum()),'median abs shift',np.median(abs(mt-ms)),'max shift',max(abs(mt-ms)));print('target condition mean gain positive',int((mt>0).sum()),'negative',int((mt<0).sum()))

if __name__=='__main__':
    stress()
    if len(sys.argv)>1: flame(sys.argv[1])

def clustered(rep=500,cap=800):
    """Independent heats. Bounded linear AR and a sticky binary Markov sensitivity."""
    import pandas as pd
    from scipy.signal import lfilter
    from pathlib import Path
    rng=np.random.default_rng(817)
    out=[]; n=1400; m=20; rho=.994
    def assess(x,law,p,unit):
        for name in ['static','bet']:
            R=1.; V=R**2+np.c_[np.zeros(rep),np.cumsum(x[:,:-1]**2,1)]
            if name=='static':
                lam=.4
                w=np.cumsum(np.stack([lam*x,-lam*x])-lam**2/8,2)
            else:
                lam=np.minimum(1.8,np.sqrt(2*np.log(40)/V))
                w=np.cumsum(np.log1p(np.stack([lam*x,-lam*x])),2)
            hit=w>=np.log(40)
            idx=np.where(hit.any(2),hit.argmax(2)+1,x.shape[1]+1)
            stop=np.minimum(idx.min(0),x.shape[1])
            d=(idx[0]<idx[1]).astype(int)-(idx[1]<idx[0]).astype(int)
            heats=stop if unit=='heat' else np.ceil(stop/n)
            out.append([law,p-.5,unit,name,rep,np.mean(d<0) if p>.5 else np.mean(d!=0),np.mean(d==1),np.mean(d==0),stop.mean(),heats.mean(),np.mean(stop*(m if unit=='heat' else 1))])
    for law in ['linear','binary']:
        for p in [.5,.6]:
            means=np.empty((rep,cap))
            for i in range(cap):
                if law=='linear':
                    eps=(rng.random((rep,n))<p)-.5
                    init=p-.5+rng.choice([-1.,1.],(rep,1))*np.sqrt(p*(1-p)*(1-rho)/(1+rho))
                    x=lfilter([1-rho],[1,-rho],eps,axis=1,zi=rho*init)[0]
                else:
                    # Stationary binary AR(1): retain or refresh. Simulate runs exactly.
                    x=np.empty((rep,n)); a=x.ravel()
                    jumps=np.flatnonzero(rng.random(a.size)<1-rho)
                    starts=np.union1d(jumps,np.arange(0,a.size,n))
                    a[:]=np.repeat((rng.random(len(starts))<p)-.5,np.diff(np.r_[starts,a.size]))
                if i==0:assess(x[:,:cap],law,p,'frame')
                # Simple random sample without replacement per heat.
                ix=np.argpartition(rng.random((rep,n)),m-1,axis=1)[:,:m]
                means[:,i]=np.take_along_axis(x,ix,axis=1).mean(1)
            assess(means,law,p,'heat')
    df=pd.DataFrame(out,columns='law gain unit method runs wrong plus abstain mean_n heats labels'.split())
    df.to_csv(Path('results/revision/ar.csv'),index=False)
    print(df.to_string(index=False))
if __name__=='__main__': clustered()
