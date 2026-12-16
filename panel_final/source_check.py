"""Independent audit of fixed panels. No imports from the candidate code.
Usage: python -B source_check.py ../adaptive_panel [--raw DIR]
Only --raw uses public source files, all local and hash-pinned; no downloads.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
from itertools import combinations
from math import comb
import numpy as np
import pandas as pd

TYPE=np.longdouble
SHA={
 'air.zip':'d4a64013fb385288a8a48d9d193ca7079b2e1bbddf6f8d458feb8c08ab2b8a2a',
 'ASE4.csv':'76d1fc176f0709f922846805b6a9d89184856fff4a1008e0d432ec605d07ea3a',
 'ASE12.csv':'2b10da0b2c66707afc1378cd0c149923730ffc7da49a6f3ff3be348a48114767',
 'mox.zip':'cb5ce4a6af1a51b933d1979952d7845f0e9baac54e15a81a1e3599e8b85905d4',
 'node_3.csv':'70be1ec7140f3cd2c539214a4e4b8dfdf81751a9636e16cf5f6988fc44ce4d3f',
 'node_5.csv':'86e8e0e94432f532e39aa10e5d69b99374016a64009e54d3d2ccd0760b00984f',
 'node_TH2_MER.csv':'17206f9952d9006bca1ee8c8623e3def9fd768bd94d503ddaebf781eb2c59c27',
 'node_TH7_KEMP.csv':'9519a5287f9cb420c2c07ff7987c0d464c4ddad474cddc9193b5d2c68c779754',
}

def verified(root):
    got=set()
    for name,digest in SHA.items():
        if not (root/name).exists(): continue
        with (root/name).open('rb') as f:
            assert hashlib.file_digest(f,'sha256').hexdigest()==digest,name
        got.add(name)
    return got

def ridge(tr,te,width):
    # Last column is the target. Fit by augmented least squares with an
    # explicit unpenalized intercept (not a normal-equation solve).
    mu=tr[:,:width].mean(0)
    sig=tr[:,:width].std(0, ddof=0)
    def feat(rows):
        return np.column_stack([np.ones(len(rows)),(rows[:,:width]-mu)/sig])
    extra=np.column_stack([np.zeros(width),np.eye(width)*np.sqrt(.3*len(tr))])
    beta=np.linalg.lstsq(np.vstack([feat(tr),extra]),np.r_[tr[:,-1],np.zeros(width)],rcond=None)[0]
    return feat(te)@beta

def record(tr,te,week,width,ref,label):
    b=ridge(tr,te,width)
    u=ridge(tr,te,te.shape[1]-1)-b
    e=te[:,-1]-b
    moment=np.column_stack([e*e,e*u,u*u])
    vals=[]; counts=[]
    for w in np.unique(week):
        sel=week==w
        counts.append(int(sel.sum()))
        vals.append(moment[sel].mean(0))
    assert counts==ref['n'].tolist(),(label,counts,ref['n'])
    gold=ref[['B','A','Q']].to_numpy()
    np.testing.assert_allclose(vals,gold,rtol=1e-10,atol=1e-10)
    return dict(panel=label,train=len(tr),target=len(te),units=len(counts),
                largest_abs_difference=float(np.max(np.abs(gold-np.array(vals)))))

def air(root,ref):
    with zipfile.ZipFile(root/'air.zip') as z, z.open('AirQualityUCI.csv') as f:
        x=pd.read_csv(f,sep=';',decimal=',',na_values=['-200','-200,0'])
    x=x.dropna(subset=['Date'])
    assert len(x)==9357
    x.index=pd.to_datetime(x['Date']+' '+x['Time'],format='%d/%m/%Y %H.%M.%S')
    assert x.index.equals(pd.date_range('2004-03-10 18:00',periods=9357,freq='h'))
    fields=['PT08.S1(CO)','T','RH','PT08.S2(NMHC)','PT08.S3(NOx)','PT08.S4(NO2)','PT08.S5(O3)','CO(GT)']
    x=x.loc['2004-03-15':'2005-04-03',fields].astype(float).replace(-200,np.nan).dropna()
    tr=x.loc[:'2004-10-17']; te=x.loc['2004-10-18':]
    week=(te.index-pd.Timestamp('2004-10-18')).days//7
    return record(tr.to_numpy(),te.to_numpy(),week,3,ref,'air_quality_CO')

def rouen(root,ref,ase,src,dst):
    x=pd.read_csv(root/f'ASE{ase}.csv',sep=';',parse_dates=['date'],index_col='date').sort_index()
    assert x.index.is_unique
    def tbl(loc,start,stop):
        z=x.loc[start:stop]
        return z[z.Location==loc][['ASE_NO2','ASE_T','ASE_HR','ASE_NO','ASE_CO','ASE_Ox',loc+'_NO2']].dropna()
    tr=tbl(src,'2021-11-01','2021-11-28')
    te=tbl(dst,'2021-12-20','2022-03-20')
    week=(te.index-pd.Timestamp('2021-12-20')).days//7
    assert len(tr)>=336 and min(np.bincount(week))>=96
    panel=f'rouen_ase{ase}_{src}_to_{dst}_NO2'
    return record(tr.to_numpy(),te.to_numpy(),week,3,ref[ref.panel==panel],panel)

def mox(root,ref):
    with zipfile.ZipFile(root/'mox.zip') as z:
        inner=z.read('gas-sensor-array-temperature-modulation.zip')
    assert hashlib.sha256(inner).hexdigest()=='4a6b4e3609aeff297dcbed084e7c85f1c88a8c5219417afebe99281c369dcd11'
    all_runs=[]
    with zipfile.ZipFile(io.BytesIO(inner)) as z:
        for file in sorted(t for t in z.namelist() if t.endswith('.csv')):
            with z.open(file) as f:
                records=pd.read_csv(f)
            s=records.iloc[:,0]
            keep=(s>=900)&(s<90900)&((s%900)>=300)&((s%900)<780)
            v=records[keep].copy()
            slots=(s[keep]//900).astype(int)
            high=v.iloc[:,5]>.55
            assert v.iloc[:,1].groupby(slots).nunique().max()==1
            assert set(slots)==set(range(1,101)) and v.groupby([slots,high]).size().min()>=200
            y=v.iloc[:,1].groupby(slots).first().to_numpy()
            temp=v.iloc[:,2:4].groupby(slots).mean().to_numpy()
            # Group first by slot, then by heater state rather than row slices.
            xm=np.log(v.iloc[:,6:20]).groupby([slots,high]).mean().to_numpy().reshape((100,2,14))
            all_runs.append(np.column_stack([temp,xm[:,:,:7].reshape(100,14),xm[:,:,7:].reshape(100,14),y]))
    assert len(all_runs)==13
    return record(all_runs[0],np.vstack(all_runs[1:]),np.repeat(np.arange(12),100),16,ref,'mox_chamber_CO')

def london(root,ordinary,converted):
    base=['no2_low_mgsv2_raw','temperature_low_sht45_celsius','humidity_low_sht45_percentage']
    aux=['no2_mid_alphasense_op1_voltage','no2_mid_alphasense_op2_voltage']
    label='no2_high_met_one_ug_m3'
    blocks={}
    for site,station,a,b,gain in [(3,'TH2_MER',230,233,.288),(5,'TH7_KEMP',247,245,.303)]:
        def utc(file,features):
            z=pd.read_csv(root/file,usecols=['timestamp_utc',*features])
            z.index=pd.to_datetime(z.pop('timestamp_utc'),utc=True,format='ISO8601')
            assert z.index.is_unique
            return z.sort_index().loc['2025-04-21':'2026-06-07',features].dropna()
        x=utc(f'node_{site}.csv',base+aux)
        yr=utc('node_'+station+'.csv',[label])
        T=x[base[1]]
        z=np.interp(T,[-30,0,10,20,30,40,50],[1.3,1.3,1.,.6,.4,.2,-1.5])
        x['converted']=((1000*x[aux[0]]-a)-z*(1000*x[aux[1]]-b))*46.0055*101.325/(gain*8.314*(273.15+T))
        def agg(frame,period,limit):
            gg=frame.groupby(frame.index.floor(period))
            return gg.mean()[gg.size()>=limit]
        blocks[site]=agg(agg(x,'15min',10).join(yr,how='inner'),'4h',12)
    results=[]
    for src,dst in [(3,5),(5,3)]:
        tr=blocks[src].loc[:'2025-10-19']
        te=blocks[dst].loc['2025-10-20':].copy()
        week=(te.index-pd.Timestamp('2025-10-20',tz='UTC')).days//7
        keep=np.bincount(week)[week]>=32
        for tag,extra,ref in [('',aux,ordinary),('_converted',['converted'],converted)]:
            fields=base+extra+[label]
            panel=f'london_{src}to{dst}_NO2'+tag
            results.append(record(tr[fields].to_numpy(),te[keep][fields].to_numpy(),week[keep],3,ref[ref.panel==panel],panel))
    return results

def refit(data,raw):
    files=verified(raw)
    evidence=data/'evidence'
    rows=[]
    if 'air.zip' in files: rows.append(air(raw,pd.read_csv(evidence/'air_moments.csv')))
    for ase,src,dst in [(4,'SUD3','QDP'),(12,'QDP','SUD3')]:
        if f'ASE{ase}.csv' in files:
            rows.append(rouen(raw,pd.read_csv(data/'stratified/outputs/rouen_moments.csv'),ase,src,dst))
    if 'mox.zip' in files: rows.append(mox(raw,pd.read_csv(evidence/'mox_moments.csv')))
    if len([x for x in files if x.startswith('node_')])==4:
        rows+=london(raw,pd.read_csv(evidence/'london_moments.csv'),pd.read_csv(evidence/'london_converted.csv'))
    return {'source_checks':rows,'sha256':{x:SHA[x] for x in sorted(files)},'not_found':sorted(set(SHA)-files)}

def solve(a,q):
    # Regret sublevel sets intersect iff the maximum left endpoint does not
    # exceed the minimum right endpoint. Bisect in regret, not in x, and never
    # select a gradient or enumerate active quadratics.
    theta=a/q
    v=np.clip(theta,0,1)
    hi=(v*(2*a-q*v)).max(axis=1)
    lo=0*hi
    for _ in range(85):
        md=(lo+hi)/2
        ds=md[:,None]/q
        span=np.sqrt((theta-v)**2+ds)
        left=theta-span
        right=theta+span
        idx=theta>1
        left[idx]=1-ds[idx]/(span[idx]+theta[idx]-1)
        idx=theta<0
        right[idx]=ds[idx]/(span[idx]-theta[idx])
        L=np.maximum(0,left.max(axis=1))
        R=np.minimum(1,right.min(axis=1))
        ok=L<=R
        hi=np.where(ok,md,hi)
        lo=np.where(ok,lo,md)
    x=(L+R)/2
    common=(v.max(axis=1)==v.min(axis=1))
    x[common]=v[common,0]
    assert ((x>=0)&(x<=1)).all()
    return x

def replay(data):
    panels={}
    for file in (list((data/'evidence').glob('*_moments.csv'))+[data/'evidence/london_converted.csv',data/'stratified/outputs/rouen_moments.csv',data/'inputs/historical.csv']):
        df=pd.read_csv(file,dtype=str)
        if 'domain' in df: df=df[df.domain=='T']
        for name,w in df.groupby('panel'):
            assert name not in panels
            panels[name]=w
    archived=pd.concat([pd.read_csv(p,dtype=str) for p in [data/'results/performance.csv',data/'stratified/outputs/quota_performance.csv']],ignore_index=True)
    assert archived['k'].isna().sum()==648
    archived['k']=archived['k'].fillna('4')  # quota_performance used four throughout
    evaluated=0; deviations={}; summaries=[]
    for (name,k),frame in archived.groupby(['panel','k']):
        src=panels[name]
        B,A,Q=[np.array(src[v].tolist(),dtype=TYPE) for v in ['B','A','Q']]
        n=len(src); k=int(k)
        sets=list(combinations(range(n),k))
        S=np.array(sets)
        H=np.array([sorted(set(range(n))-set(s)) for s in sets])
        x0=solve(A[S],Q[S])
        d=(A[S]<=0).sum(1)
        ones=np.ones_like(x0)
        pooled=(A[S].sum(1)/Q[S].sum(1)).clip(0,1)
        v=(A/Q).clip(0,1)
        for c,ff in frame.groupby('c'):
            cv=TYPE(c)
            cap=((A+np.sqrt(A*A+cv*B*Q))/Q).clip(0,1)
            sortedcap=np.sort(cap[S],axis=1)
            r1=sortedcap[:,0]
            acts={'off':0*ones,'full':ones,'half':ones/2,'mean':pooled,'mm':x0,'cap':r1,
                  'cap_mean':np.minimum(pooled,r1),'rank1':np.minimum(x0,r1)}
            if k==4:
                acts['1112']=np.minimum(x0,sortedcap[np.arange(len(S)),(d==3).astype(int)])
            for rule,rr in ff.groupby('rule'):
                t=acts[rule][:,None]
                gain=(2*A[H]-Q[H]*t)*t
                # Score directly against the loss inequality, not sorted caps.
                count=(-gain>cv*B[H]).sum(1)
                regret=((2*A[H]-Q[H]*v[H])*v[H]-gain).max(1)
                for row in rr.itertuples():
                    use={'uniform':np.ones(len(S),dtype=bool),'pooled':np.ones(len(S),dtype=bool),
                         'prefix':np.arange(len(S))==0,'quota':(S<(n+1)//2).sum(1)==2}[row.design]
                    cc=count[use]
                    h=int(row.h)
                    counts=[len(cc),len(cc)*(n-k),int(cc.sum()),int((cc>0).sum()),int((cc>=h).sum()),int((t[use]==0).sum())]
                    expect=[int(a) for a in (row.draws,row.positions,row.breaches,row.any,row.tail,row.off_draws)]
                    assert counts==expect,(name,k,c,rule,row.design,counts,expect)
                    for m,y in {'mix':t[use].mean(),'gain':gain[use].mean(),'worst':regret[use].mean(),'downside':np.maximum(0,-gain[use]).mean()}.items():
                        z=TYPE(getattr(row,m))
                        assert abs(y-z)<=TYPE('1e-10')*(1+abs(z)),(name,k,c,rule,row.design,m,float(y-z))
                        deviations[m]=max(deviations.get(m,0),float(abs(y-z)))
                    if k==4 and cv==TYPE('.01') and row.design=='pooled' and rule=='1112':
                        y=acts['rank1']
                        old=((Q[H]*y[:,None]-2*A[H])*y[:,None]>cv*B[H]).sum(1)
                        assert (cc>=old).all()
                        summaries.append(dict(panel=name,n=n,draws=len(cc),adverse=int((A<=0).sum()),enabled=int((d==3).sum()),
                              changes=int((t[:,0]>y).sum()),more_breaches=int((cc>old).sum()),extra_breaches=int((cc-old).sum())))
                    evaluated+=1
    assert evaluated==2156 and len(summaries)==8
    return dict(performance_rows=evaluated,discrete_disagreements=0,largest_abs_numeric_deviation=deviations,opportunities=summaries)

if __name__=='__main__':
    if not __debug__: raise SystemExit('Do not use -O')
    ap=argparse.ArgumentParser()
    ap.add_argument('base',type=Path)
    ap.add_argument('--raw',type=Path)
    a=ap.parse_args()
    ans={'replay':replay(a.base)}
    if a.raw is not None: ans['refit']=refit(a.base,a.raw)
    print(json.dumps(ans,indent=2,sort_keys=True))
