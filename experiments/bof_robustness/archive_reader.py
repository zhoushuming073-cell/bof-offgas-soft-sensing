"""Retrospective matched training composition experiment, frozen protocol ec81228.
Run: OPENBLAS_NUM_THREADS=1 python matched_composition.py /path/to/Data.zip
Uses a numeric BIFF12 reader for speed; verifies each heat's header and sampled rows
against pyxlsb, and compares prior numerical anchors separately.
"""
import sys, io, zipfile, hashlib, re, tempfile, json, platform
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import numpy as np
import pandas as pd
from numba import njit
from scipy.interpolate import BSpline
from scipy.optimize import nnls
from scipy.signal import savgol_filter
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.cross_decomposition import PLSRegression
from pyxlsb import open_workbook
OUT=Path(__file__).resolve().parent
ARCH=Path(sys.argv[1]) if len(sys.argv)>1 else OUT.parent/'Data.zip'
HASH='cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727'
@njit
def read_numeric(buf,nrows,ncols):
    # Preserve the integer bit patterns of doubles, then decode RK cells separately.
    vals=np.zeros((nrows,ncols),np.uint64); types=np.zeros((nrows,ncols),np.uint8)
    i=0; row=-1; active=False
    while i<len(buf):
        typ=0
        for k in range(4):
            b=int(buf[i]);i+=1;typ+=b<<(8*k)
            if b<128:break
        size=0
        for k in range(4):
            b=int(buf[i]);i+=1;size+=(b&127)<<(7*k)
            if b<128:break
        if typ==401:active=True
        elif typ==402:break
        elif active and typ==0:
            row=0
            for k in range(4):row+=int(buf[i+k])<<(8*k)
        elif active and typ in (2,5,9) and 0<=row<nrows:
            col=0
            for k in range(4):col+=int(buf[i+k])<<(8*k)
            if 0<=col<ncols:
                n=4 if typ==2 else 8
                v=np.uint64(0)
                for k in range(n):v |= np.uint64(buf[i+8+k])<<np.uint64(8*k)
                vals[row,col]=v;types[row,col]=typ
        i+=size
    return vals,types

def read_heat(payload):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/'heat.xlsb';p.write_bytes(payload)
        with open_workbook(p) as b,b.get_sheet(1) as s:
            n=s.dimension.h; m=s.dimension.w;it=s.rows(); header=[c.v for c in next(it)];check=np.array([[c.v for c in next(it)] for _ in range(3)],float)
    with zipfile.ZipFile(io.BytesIO(payload)) as w:
        buf=np.frombuffer(w.read('xl/worksheets/sheet1.bin'),dtype=np.uint8)
    bits,types=read_numeric(buf,n,m)
    assert m==2051 and np.isin(types[1:], [2,5,9]).all(),np.unique(types[1:],return_counts=True)
    a=bits.view(np.float64).copy();rk=types==2;v=bits[rk].astype(np.uint32);isint=(v&2)!=0;vv=((v.astype(np.uint64)&0xfffffffc)<<32).view(np.float64);vv[isint]=(v[isint].view(np.int32)>>2);vv[(v&1)!=0]/=100;a[rk]=vv
    a=a[1:]; assert np.array_equal(a[:3],check) and np.isfinite(a).all() and np.all(np.diff(a[:,0])==1)
    w=np.array(header[1:-3],float);assert len(w)==2047 and np.all(np.diff(w)>0)
    return a,w
@lru_cache(None)
def basis(n,s,dt):
    t=np.arange(n)*dt;k=np.r_[[0.]*4,np.arange(s,t[-1],s),[t[-1]]*4];b=BSpline(k,np.eye(len(k)-4),3,extrapolate=False);a=b.antiderivative();A=a(t)-a(0);return A,b(t),np.diff(np.eye(A.shape[1]),n=2,axis=0)
def fit(O,s,lam,dt):
    A,B,D=basis(len(O),s,dt);y=O-O[0];w=np.ones(len(O))
    for _ in range(2):
        X=np.vstack([A*np.sqrt(w)[:,None],np.sqrt(lam)*D]);Y=np.r_[y*np.sqrt(w),np.zeros(len(D))];c=nnls(X,Y,maxiter=500)[0];r=y-A@c;m=np.median(r);sd=max(1.4826*np.median(abs(r-m)),.1);w=np.minimum(1.,1.345*sd/np.maximum(abs(r-m),1e-9))
    return B@c,O[0]+A@c

def online(O,dt):
    q=np.zeros(len(O));oh=np.empty(len(O));oh[0]=O[0]
    for i in range(1,len(O)):
        j=max(0,i-int(30/dt));qq,oo=fit(O[j:i+1],5.,10.,dt);q[i]=qq[-1];oh[i]=oo[-1]
    return q,oh

def load():
    with ARCH.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==HASH
    d={}; grid=np.linspace(345,1015,256)
    with zipfile.ZipFile(ARCH) as z:
        for name in sorted(z.namelist()):
            if not name.endswith('.xlsb'):continue
            h=re.search(r'6[BC]\d+',name)[0];a,w=read_heat(z.read(name));dt=1. if h=='6C02057' else .5
            t=np.arange(len(a))*dt;idx=np.arange(round(60/dt),len(t));i=idx-round(30/dt);assert np.all(t[i]<=t[idx]-30)
            q,oh=online(a[:,-3],dt);O=np.maximum.accumulate(np.maximum(oh-oh[0],0));j=np.maximum(0,np.arange(len(t))-round(60/dt));q60=(O-O[j])/np.maximum(t-t[j],dt)
            u=np.maximum.accumulate(O[i]+1.25*30*O[i]/np.maximum(t[i],1));p=u/1000
            P=np.c_[p,p*p,p*p*p,np.maximum(p[:,None]-np.arange(.5,4,.5),0)**2,q[i],q60[i],O[i]/np.maximum(t[i],1),t[i]/100,q[i]*p,q60[i]*p]
            x=a[i,1:-3];raw=np.stack([np.interp(grid,w,v) for v in x]);mask=x<65535;assert mask.any(1).all();masked=np.stack([np.interp(grid,w[k],v[k]) for v,k in zip(x,mask)])
            d[h]=dict(P=P,Y=a[idx,-2:],raw=raw,grid=masked,I=np.arange(0,len(i),round(1/dt)))
            print('read',h,len(a),len(i),flush=True)
    assert len(d)==10 and sum(len(v['Y']) for v in d.values())==12449
    return d

def transform(x,ref):
    z=x-x.mean(1,keepdims=True);u=ref-ref.mean();slope=(z*u).sum(1,keepdims=True)/(u@u)
    return dict(grid=x,SNV=z/np.maximum(z.std(1,keepdims=True),1e-8),MSC=ref.mean()+z/np.where(abs(slope)<1e-8,1,slope),SG=savgol_filter(x,11,2,deriv=1,delta=670/255,axis=1,mode='nearest'))

def learner(kind,X,Y):
    m=make_pipeline(StandardScaler(),Ridge(alpha=.3*len(X))) if kind=='ridge' else PLSRegression(n_components=8)
    return m.fit(X,Y)

def run(d):
    B=tuple(h for h in d if h.startswith('6B'));C=tuple(h for h in d if h.startswith('6C'));rows=[]
    for direction,S,T,ks in [('BC',B,C,(2,3)),('CB',C,B,(2,3,4,5))]:
        # Cache models by training subset: multiple held-out source heats share fits.
        for k in ks:
            for tr in combinations(S,k):
                valid=tuple(h for h in S if h not in tr); assert not set(tr)&set(valid+T) and not set(valid)&set(T)
                stack=lambda name:np.vstack([d[h][name][d[h]['I']] for h in tr]);ref=stack('grid').mean(0)
                Z={h:dict(raw=d[h]['raw'],**transform(d[h]['grid'],ref)) for h in S+T}; y=stack('Y'); xp=stack('P')
                for kind in ('ridge','pls'):
                    bm=learner(kind,xp,y);bs={h:np.clip(bm.predict(d[h]['P']),0,100) for h in valid+T}
                    for prep in ('raw','grid','SNV','MSC','SG'):
                        x={h:np.c_[d[h]['P'],Z[h][prep]] for h in S+T};fm=learner(kind,np.vstack([x[h][d[h]['I']] for h in tr]),y)
                        metrics={}
                        for h in valid+T:
                            b=bs[h];f=np.clip(fm.predict(x[h]),0,100);Y=d[h]['Y'];e=Y-b;delta=f-b;rb=(e**2).mean(0);rf=((Y-f)**2).mean(0);A=(e*delta).mean(0);Q=(delta**2).mean(0);half=(e**2-(e-.5*delta)**2).mean(0);D=rb-rf;assert np.max(abs(D-(2*A-Q)))<1e-9
                            metrics[h]=(len(Y),rb,rf,D,A,Q,half)
                        for v in valid:
                            for h in (v,)+T:
                                n,*m=metrics[h]
                                for g,gas in enumerate(('CO2','CO')):rows.append([direction,k,v,'|'.join(tr),kind,prep,'S' if h==v else 'T',h,gas,n,*[a[g] for a in m]])
            print('fitted',direction,k,flush=True)
    a=pd.DataFrame(rows,columns='direction k validation train model prep domain heat gas n rb rf D A Q half'.split());a.to_csv(OUT/'unit_scores.csv',index=False)
    keys='direction k validation train model prep gas'.split();ss=a[a.domain=='S'].set_index(keys);tt=a[a.domain=='T'].groupby(keys)[['D','A','Q','half','rb','rf']].mean();pairs=ss[['D','A','Q','half','rb','rf']].join(tt,lsuffix='_S',rsuffix='_T').reset_index();pairs.to_csv(OUT/'pairs.csv',index=False)
    rr=[]
    for key,g in pairs.groupby('direction k validation model prep gas'.split()):
        p=g[g.D_S>0];rr.append([*key,len(g),len(p),int((p.D_T<0).sum()),g.D_S.min(),g.D_S.max(),g.D_T.min(),g.D_T.max(),p.D_T.min(),p.D_T.max(),bool((p.D_T<0).any() and (p.D_T>0).any())])
    s=pd.DataFrame(rr,columns='direction k validation model prep gas n source_positive reversal DS_min DS_max DT_min DT_max positive_DT_min positive_DT_max straddles'.split());s.to_csv(OUT/'composition_summary.csv',index=False)
    # Historical LOHO numerical anchors and fixed training example. No selection.
    print('anchors:',pairs.query("direction=='CB' and k==5 and model=='ridge' and prep=='grid' and gas=='CO2'")[["D_S","D_T"]].mean().to_dict())
    print('rows',len(a),'pairs',len(pairs),'summary',len(s))
    (OUT/'manifest.json').write_text(json.dumps(dict(protocol='ec81228ecc73e04ca1981cc29c1320ef09b55016',raw_sha256=HASH,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,rows=len(a),pairs=len(pairs)),indent=2))
if __name__=='__main__':run(load())
