"""Clock-1 comparison. Run from repository root after preparing data/cache."""
from pathlib import Path
import sys,zipfile,io,re
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter
from sklearn.cross_decomposition import PLSRegression
from xgboost import XGBRegressor
from python_calamine import CalamineWorkbook
sys.path.insert(0,'data/cache')
import run as r
from prepare import online
OUT=Path('results/revision')
def load(path):
    raw={}
    with zipfile.ZipFile(path) as z:
        for name in sorted(z.namelist()):
            if not name.endswith('.xlsb'): continue
            h=re.search(r'6[BC]\d+',name)[0]
            sh=CalamineWorkbook.from_filelike(io.BytesIO(z.read(name))).get_sheet_by_index(0)
            rows=sh.to_python()
            w=np.array(rows[0][1:-3],float)
            a=np.asarray(rows[1:],float)
            assert w.size==2047 and np.all(np.diff(w)>0) and np.array_equal(a[:,-2:],r.D[h]['gas'])
            raw[h]=(a[:,1:-3],w,a[:,-3])
    return raw

def optics(x,w):
    grid=np.linspace(345,1015,256)
    mask=(x<65535)
    assert mask.any(1).all()
    return np.stack([np.interp(grid,w[k],row[k]) for row,k in zip(x,mask)])

def prep(x,ref):
    z=x-x.mean(1,keepdims=True)
    u=ref-ref.mean()
    slope=(z*u).sum(1,keepdims=True)/(u@u)
    return dict(grid=x,SNV=z/np.maximum(z.std(1,keepdims=True),1e-8),
                MSC=ref.mean()+z/np.where(abs(slope)<1e-8,1,slope),
                SG=savgol_filter(x,11,2,deriv=1,delta=670/255,axis=1,mode='nearest'))
def lag(x,dt):
    return np.column_stack([x[np.maximum(0,np.arange(len(x))-round(t/dt))] for t in (0,1,2,4)])
def tcn(x,y):
    # Single causal temporal convolution, tanh, pointwise linear readout. Full-batch Adam.
    rng=np.random.default_rng(320)
    p=[rng.normal(size=(x.shape[1],24))/np.sqrt(x.shape[1]),np.zeros(24),
       rng.normal(size=(24,2))/np.sqrt(24),np.zeros(2)]
    m=[0]*4; v=[0]*4
    for k in range(1,81):
        a,b,c,d=p
        z=np.tanh(x@a+b); e=(z@c+d-y)/len(y); g=(e@c.T)*(1-z*z)
        for j,t in enumerate([x.T@g,g.sum(0),z.T@e,e.sum(0)]):
            m[j]=.9*m[j]+.1*t; v[j]=.999*v[j]+.001*t*t
            p[j]-=.005*(m[j]/(1-.9**k))/(np.sqrt(v[j]/(1-.999**k))+1e-8)
    return lambda x:np.tanh(x@p[0]+p[1])@p[2]+p[3]
def main(path):
    raw=load(path)
    grid={h:optics(x,w) for h,(x,w,o) in raw.items()}
    a=np.vstack([r.D[h]['gas'] for h in r.H])
    rate=np.max([np.max(np.abs(np.diff(r.D[h]['gas'],axis=0)),0)/r.D[h]['dt'] for h in r.H],0)
    pd.DataFrame(dict(gas=['CO2','CO'],n=len(a),minimum=a.min(0),p01=np.quantile(a,.01,axis=0),p99=np.quantile(a,.99,axis=0),maximum=a.max(0),rate_per_s=rate)).to_csv(OUT/'range.csv',index=False)
    scores=[]; checks=[]; models={}
    for split,tr,te in [('BC',r.B,r.C),('CB',r.C,r.B)]+[('LOHO',tuple(j for j in r.H if j!=h),(h,)) for h in r.H]:
        assert not set(tr)&set(te)
        ref=np.vstack([grid[h] for h in tr]).mean(0)
        def features(h,cut=None):
            x,w,o=raw[h]; dt=r.D[h]['dt']; i=r.D[h]['idx']-round(30/dt)
            if cut is None:
                X=grid[h]; P=r.feat(h,30)[1]['process']
            else:
                X=optics(x[:cut],w);i=i[i<cut]
                q,oh=online(o[:cut],dt)
                rec=r.D[h].copy(); O=np.maximum.accumulate(np.maximum(oh-oh[0],0))
                rec.update(q=q,O=O,idx=i+round(30/dt))
                t=np.arange(cut)*dt; j=np.maximum(0,np.arange(cut)-round(60/dt))
                rec['q60']=(O-O[j])/np.maximum(t-t[j],dt)
                P=r.features(rec,30)[1]['process']
            F={k:np.c_[P,v] for k,v in prep(X[i],ref).items()}
            F['treeP']=P
            F['TCN']=lag(np.c_[P,F['SNV'][:,16:].reshape(len(i),32,8).mean(2)],dt)
            return F
        F={h:features(h) for h in r.H}
        Y={h:r.D[h]['gas'][r.D[h]['idx']] for h in r.H}
        y=np.vstack([Y[h][::round(1/r.D[h]['dt'])] for h in tr])
        models={}
        for k in ['grid','SNV','MSC','SG','XGB','treeP','TCN']:
            key='SNV' if k=='XGB' else k
            X=np.vstack([F[h][key][::round(1/r.D[h]['dt'])] for h in tr])
            if k=='TCN':
                mu=X.mean(0); sd=np.maximum(X.std(0),1e-6); ym=y.mean(0);ys=y.std(0)
                model=tcn(np.clip((X-mu)/sd,-5,5),(y-ym)/ys)
                fn=lambda x:ym+ys*model(np.clip((x-mu)/sd,-5,5))
            elif k in ('XGB','treeP'):
                tree=XGBRegressor(n_estimators=120,max_depth=4,learning_rate=.05,subsample=1.,colsample_bytree=.8,n_jobs=1,random_state=320,tree_method='hist').fit(X,y)
                fn=tree.predict
            else:
                fn=PLSRegression(n_components=8).fit(X,y).predict
            models[k]=(key,fn)
        for h in te:
            a=r.D[h];dt=a['dt']; y0=Y[h]
            preds={k:np.maximum(0,fn(F[h][key])).astype(float) for k,(key,fn) in models.items()}
            for cut in [round(120/dt),len(a['t'])//2,len(a['t'])-round(30/dt)-2]:
                sub=features(h,cut)
                for k,(key,fn) in models.items():
                    p=np.maximum(0,fn(sub[key])); dif=abs(p-preds[k][:len(p)]).max()
                    checks.append((split,h,k,cut,dif)); assert dif<1e-10,(h,k,cut,dif)
            for g,gas in enumerate(['CO2','CO']):
                yv=y0[:,g]; ps,_=r.candidates(tr,h,g,'30');sel=r.select(tr,g,'30')
                vals={k:v[:,g] for k,v in preds.items()}
                vals.update({k:ps[k][sel[k][0][0]] for k in ['mean','prior','fusion','physics','process']})
                for k,p in vals.items():
                    scores.append([split,h,gas,k,len(p),r.r2(yv,p),np.mean((yv-vals['mean'])**2-(yv-p)**2),np.sqrt(np.mean((p-yv)**2)),abs(p-yv).mean(),sel[k][0][0] if k in sel else k])
                if split=='BC':
                    np.savez('data/'+h+gas+'.npz',y=yv,b=np.clip(vals['mean'],0,100),f=np.clip(vals['fusion'],0,100),dt=dt)
            print(split,h,flush=True)
    pd.DataFrame(checks,columns=['split','heat','model','cut','maxerr']).to_csv(OUT/'prefix.csv',index=False)
    a=pd.DataFrame(scores,columns=['split','heat','gas','model','n','r2','D','rmse','mae','choice'])
    a.to_csv(OUT/'bof_folds.csv',index=False)
    s=a.groupby(['split','gas','model'])[['r2','D','rmse','mae']].mean()
    s.to_csv(OUT/'bof.csv');print(s.r2.unstack(['split','gas']))
if __name__=='__main__':main(sys.argv[1])
