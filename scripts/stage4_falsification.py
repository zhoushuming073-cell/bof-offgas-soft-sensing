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
    flame(sys.argv[1])
