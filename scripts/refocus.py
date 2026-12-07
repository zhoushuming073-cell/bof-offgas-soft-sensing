"""Frozen auxiliary measurement contrasts. Use from the repository root."""
from pathlib import Path
import sys, hashlib, platform, json, importlib.metadata as md
import numpy as np
import pandas as pd
from sklearn.cross_decomposition import PLSRegression
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import KFold
from xgboost import XGBRegressor
from revision_bof import r,load,optics,prep
sys.path.insert(0,'experiments/external_validation_round1')
import run_zenodo_transfer as flame
OUT=Path('results/refocus');OUT.mkdir(exist_ok=True,parents=True)
SEED=20261208
rows=[];audit=[];protocol=Path('PRIMARY_EXPERIMENT_PROTOCOL.md')
def digest(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def learner(kind,X,Y):
    if kind=='ridge': m=make_pipeline(StandardScaler(),Ridge(alpha=.3*len(X)))
    elif kind=='pls':m=PLSRegression(n_components=8)
    else:m=XGBRegressor(n_estimators=120,max_depth=4,learning_rate=.05,colsample_bytree=.8,n_jobs=1,random_state=320,tree_method='hist')
    return m.fit(X,Y)
def record(tag,fold,tr,domain,unit,gas,stage,y,b,f):
    e=y-b;h=f-b; rb=np.mean(e*e);rf=np.mean((y-f)**2); A=np.mean(e*h);Q=np.mean(h*h)
    D=rb-rf;half=rb-np.mean((y-(b+.5*h))**2)
    assert abs(D-(2*A-Q))<1e-9 and abs(half-A+.25*Q)<1e-9
    v=np.var(y)
    rows.append([*tag,fold,'|'.join(tr),domain,unit,gas,stage,len(y),np.mean(y),np.mean(y*y),rb,rf,np.sqrt(rb),np.sqrt(rf),1-rb/v if v else np.nan,1-rf/v if v else np.nan,D,A,Q,half])
def bof(path):
    raw=load(path); grid={};mask={};P={};Y={};I={};stage={};meta=[]
    for h,(x,w,o) in raw.items():
        a=r.D[h];idx=a['idx'];dt=a['dt'];i=idx-round(30/dt)
        assert (a['t'][i]<=a['t'][idx]-30).all()
        P[h]=r.feat(h,30)[1]['process'];Y[h]=a['gas'][idx]
        grid[h]=np.stack([np.interp(np.linspace(345,1015,256),w,t) for t in x[i]])
        mask[h]=optics(x[i],w);I[h]=np.arange(0,len(i),round(1/dt))
        stage[h]=np.digitize(a['O'][i],[1000,2000])
        meta.append([h,len(x),len(i),w.min(),w.max(),(x>=65535).sum(),(x>=65535).mean(),(x[i]>=65535).any(1).mean(),o[-1]-o[0],*Y[h].mean(0),*np.bincount(stage[h],minlength=3)])
    pd.DataFrame(meta,columns='heat frames scored wl_min wl_max saturated frac rows_clipped netO CO2 CO early mid late'.split()).to_csv(OUT/'metrology.csv',index=False)
    del raw
    for scope,C in [('full',r.C),('omit57',r.CR)]:
        for direction,S,T in [('BC',r.B,C),('CB',C,r.B)]:
            pairs=[('loho',h,tuple(j for j in S if j!=h),(h,)) for h in S]
            pairs.append(('hold','fixed',S[:len(S)//2],S[len(S)//2:]))
            for scheme,fold,tr,valid in pairs:
                assert not (set(tr)&set(valid+T)) and not set(valid)&set(T)
                stack=lambda d:np.vstack([d[j][I[j]] for j in tr])
                ref=stack(mask).mean(0); Z={j:dict(raw=grid[j],**prep(mask[j],ref)) for j in S+T}
                y=stack(Y); xp=stack(P)
                for kind in ['ridge','pls','xgb']:
                    bm=learner(kind,xp,y)
                    for method in (['SNV'] if kind=='xgb' else ['raw','grid','SNV','MSC','SG']):
                        tag=('BOF',scope,direction,scheme,kind,method)
                        x={j:np.c_[P[j],Z[j][method]] for j in S+T}
                        fm=learner(kind,stack(x),y)
                        for j in valid+T:
                            domain='S' if j in valid else 'T'
                            b=np.clip(bm.predict(P[j]).astype(float),0,100);f=np.clip(fm.predict(x[j]).astype(float),0,100)
                            n=len(b)//2
                            short=grid[j][:n] if method=='raw' else prep(mask[j][:n],ref)[method]
                            tail=np.clip(fm.predict(np.c_[P[j][:n],short]).astype(float),0,100)
                            err=max(abs(tail-f[:n]).max(),abs(np.clip(bm.predict(P[j][:n]).astype(float),0,100)-b[:n]).max())
                            audit.append([*tag,fold,j,n,err]);assert err<1e-10
                            for g,gas in enumerate(['CO2','CO']):
                                for a in [-1,0,1,2]:
                                    ix=np.ones(len(b),bool) if a<0 else stage[j]==a
                                    if ix.any(): record(tag,fold,tr,domain,j,gas,a,Y[j][ix,g],b[ix,g],f[ix,g])
                print(scope,direction,scheme,fold,flush=True)
    pd.DataFrame(audit,columns='dataset scope direction scheme model prep fold heat cut maxdiff'.split()).to_csv(OUT/'prefix.csv',index=False)
def zen(path):
    flame.ZIP=path
    def agg(t):
        X,Y,w=t;cond,i,n=np.unique(Y,axis=0,return_inverse=True,return_counts=True)
        assert len(cond)==303 and (n==10).all()
        return np.stack([X[i==j].mean(0) for j in range(303)]),cond,w
    (x,a,w),(u,b,v)=map(agg,flame.load_data())
    assert np.array_equal(a,b) and np.allclose(w,v)
    corr=[np.corrcoef(p,q)[0,1] for p,q in zip(x,u)]
    pd.DataFrame(dict(condition=range(303),shape_r=corr,level_ratio=u.mean(1)/x.mean(1))).to_csv(OUT/'repeat.csv',index=False)
    for k,(train,test) in enumerate(KFold(5,shuffle=True,random_state=SEED).split(a)):
        assert not set(train)&set(test)
        for mode in ['raw','SNV']:
            def transform(z):
                if mode=='raw':return z
                blocks=np.split(z,2,axis=1)
                return np.hstack([(t-t.mean(1,keepdims=True))/np.maximum(t.std(1,keepdims=True),1e-9) for t in blocks])
            X=transform(x);U=transform(u)
            for kind in ['ridge','pls']:
                tag=('Zenodo','full','12','group',kind,mode)
                models=[learner(kind,X[train,:p],a[train,1]) for p in (512,1024)]
                for dom,z,y in [('S',X,a),('T',U,b)]:
                    base,fuse=[np.clip(m.predict(z[test,:p]).ravel(),0,10) for m,p in zip(models,[512,1024])]
                    for i,j in enumerate(test):
                        record(tag,str(k),('other4folds',),dom,str(j),'CO2',-1,y[j:j+1,1],base[i:i+1],fuse[i:i+1])
    print('Zenodo',np.median(corr))
def hall(path):
    x=pd.read_csv(path,low_memory=False);x['day']=x.Date.str[:10]
    cols=['CO2_Room','Temperature_Room','Humidity_Room','PM10_Room','VOC_Room_RAW','H2_Room']
    z=x[x.scenario_label!='Background']
    z.groupby(['day','scenario_label','experiment_number']).agg(rows=('CO_Room','size'),nodes=('Sensor_ID','nunique'),start=('Date','min'),end=('Date','max')).to_csv(OUT/'hall_groups.csv')
    x.groupby('day').agg(rows=('CO_Room','size'),nodes=('Sensor_ID','nunique'),mean=('CO_Room','mean'),maximum=('CO_Room','max'),temp=('Temperature_Room','mean'),humidity=('Humidity_Room','mean'),scenarios=('scenario_label','nunique')).to_csv(OUT/'hall_days.csv')
    j=x.groupby(['day','Sensor_ID'])
    info=dict(rows=len(x),fields=len(x.columns)-1,missing_CO=int(x.CO_Room.isna().sum()),duplicate_node_time=int(x.duplicated(['Sensor_ID','Date']).sum()),UV=[c for c in x if 'UV' in c],identical=[c for c in cols if x[c].equals(x.CO_Room)],n_days_per_experiment=z.groupby('experiment_number').day.nunique().to_dict(),node_days=len(j),range_start=x.Date.min(),range_end=x.Date.max(),corr=x[cols].corrwith(x.CO_Room).to_dict())
    (OUT/'hall.json').write_text(json.dumps(info,indent=2))
if __name__=='__main__':
    files=sys.argv[1:];assert len(files)==3
    meta=dict(python=platform.python_version(),platform=platform.platform(),seed=SEED,versions={p:md.version(p) for p in ['numpy','scipy','scikit-learn','pandas','python-calamine','pyxlsb','xgboost-cpu']},hashes={Path(p).name:digest(p) for p in files+[protocol,Path(__file__),'scripts/revision_bof.py','data/cache/run.py','data/cache/prepare.py','experiments/external_validation_round1/run_zenodo_transfer.py']})
    expected=['cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727','b431b611a44e4282510bd53158aaa71512554481433d8f3a90f9475c17134839','925aa32cdb9ba8af7bef180b1ee0997f9f29e97b9c23a504c19463918c5828ca']
    assert list(meta['hashes'].values())[:3]==expected
    (OUT/'manifest.json').write_text(json.dumps(meta,indent=2))
    hall(files[1]);zen(files[2]);bof(files[0])
    df=pd.DataFrame(rows,columns='dataset scope direction scheme model prep fold train domain unit gas stage n y y2 rb rf rmseb rmsef r2b r2f D A Q half'.split())
    df.to_csv(OUT/'units.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print('score rows',len(df))
