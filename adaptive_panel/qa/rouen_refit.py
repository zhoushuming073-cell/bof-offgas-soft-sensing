"""Independent ASE4/ASE12 raw refit and direct minimax replay.

python -B qa/rouen_refit.py DIRECTORY_WITH_ORIGINAL_FILES
No downloads, no output files, no imports from production modules.
"""
from datetime import datetime as dt
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import csv
import json
import sys
import numpy as np

HERE=Path(__file__).resolve().parents[1]/'stratified'/'outputs'


def expected(filename, key):
    with (HERE/filename).open(encoding='utf8') as f:
        return [row for row in csv.DictReader(f) if row['panel']==key]


def test(folder,dataid,src,dst,sha):
    path=folder/f'ASE{dataid}.csv'
    assert sha256(path.read_bytes()).hexdigest()==sha
    train=dt.fromisoformat('2021-11-01')
    first=dt.fromisoformat('2021-12-20')
    used={j:[] for j in range(-1,13)}
    seen=set()
    with path.open(encoding='utf8') as f:
        for row in csv.DictReader(f,delimiter=';'):
            t=dt.fromisoformat(row['date'])
            assert t not in seen and not (t.minute+t.second+t.microsecond)
            seen.add(t)
            j=(t-first).days//7
            if 0<=(t-train).days<28: j=-1
            elif j not in range(13): continue
            if row['Location']!=(src if j==-1 else dst): continue
            rec=[row['ASE_'+x] for x in ['NO2','T','HR','NO','CO','Ox']]+[row[row['Location']+'_NO2']]
            try:
                yy=[float(z) for z in rec]
            except ValueError:
                continue
            if np.isfinite(yy).all(): used[j].append(yy)
    ts=np.array(used[-1])
    assert len(ts)>=336
    weeks=[np.array(used[j]) for j in range(13) if len(used[j])>=96]
    n=len(weeks)
    assert n==13
    name=f'rouen_ase{dataid}_{src}_to_{dst}_NO2'
    known=expected('rouen_moments.csv',name)
    assert len(known)==n and [int(t['n']) for t in known]==list(map(len,weeks))

    def predict(m):
        xx,Y=ts[:,:m],ts[:,6]
        s=xx.std(0)
        z=(xx-xx.mean(0))/s
        lhs=np.vstack((np.c_[np.ones(len(z)),z],np.c_[np.zeros(m),np.eye(m)*(len(z)*.3)**.5]))
        rhs=np.r_[Y,np.zeros(m)]
        theta=np.linalg.lstsq(lhs,rhs,rcond=None)[0]
        return lambda week:np.c_[np.ones(len(week)),(week[:,:m]-xx.mean(0))/s]@theta

    reg0,reg1=predict(3),predict(6)
    M=[]
    for t in weeks:
        b=reg0(t)
        e=t[:,6]-b
        u=reg1(t)-b
        M.append([e@e/len(e),e@u/len(e),u@u/len(e)])
    B,A,Q=np.array(M).T
    match=np.array([[float(t[k]) for k in ('B','A','Q')] for t in known])
    error=float(np.max(np.abs(M-match)))
    assert error<1e-8 and np.array_equal(match[:,1]>0,A>0)
    k=4
    h=next(h for h in range(1,n-k+1) if comb(n-h,k)*5<=comb(n,k))
    u=np.clip(A/Q,0,1)
    z=u*(2*A-Q*u)
    caps=np.minimum(1,(A+np.sqrt(A*A+.01*B*Q))/Q)

    def pair(i,j):
        p=[Q[i]-Q[j],2*(A[j]-A[i]),z[i]-z[j]]
        return [x.real for x in np.roots(p) if np.isreal(x) and 0<x<1]

    roots={(i,j):pair(i,j) for i,j in combinations(range(n),2)}
    metrics=[]
    for sub in combinations(range(n),k):
        C=list(sub)
        U=[j for j in range(n) if j not in C]
        X=np.array([0.,1.,*u[C],*[x for p in combinations(C,2) for x in roots[p]]])[:,None]
        mm=X[np.argmin((z[C]-X*(2*A[C]-Q[C]*X)).max(axis=1)),0]
        x=min(mm,min(caps[C]))
        gain=x*(2*A[U]-Q[U]*x)
        v=sum(gain<-.01*B[U])
        metrics.append((int(sum(i<(n+1)//2 for i in C)==2),v,int(v>0),int(v>=h),int(x==0),
                        x,gain.mean(),max(z[U]-gain),np.maximum(0,-gain).mean()))
    vals=np.array(metrics)
    targets=expected('quota_performance.csv',name)
    out=dict(archive=path.name,training=len(ts),test=sum(map(len,weeks)),max_moment_error=error)
    for design,m in [('pooled',vals),('quota',vals[vals[:,0]>0]),('prefix',vals[:1])]:
        row,=[t for t in targets if t['design']==design and t['rule']=='rank1' and t['c']=='0.01']
        assert int(row['draws'])==len(m) and h==int(row['h'])
        assert list(m[:,1:5].sum(0))==[int(row[k]) for k in ('breaches','any','tail','off_draws')]
        assert np.max(np.abs(m[:,5:].mean(0)-[float(row[k]) for k in ('mix','gain','worst','downside')]))<1e-8
        out[design]=dict(draws=len(m),tail=int(m[:,3].sum()))
    return out


if __name__=='__main__':
    if not __debug__: raise RuntimeError('No -O')
    src=Path(sys.argv[1])
    a=test(src,4,'SUD3','QDP','76d1fc176f0709f922846805b6a9d89184856fff4a1008e0d432ec605d07ea3a')
    b=test(src,12,'QDP','SUD3','2b10da0b2c66707afc1378cd0c149923730ffc7da49a6f3ff3be348a48114767')
    print(json.dumps([a,b],indent=2))
