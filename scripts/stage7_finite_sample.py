"""Matched-objective exploratory benchmark. Python numpy scipy numba.
Common Bernoulli streams/selection uniforms. Conservative cell/dual bounds.
"""
import numpy as np
from numba import njit
import math,csv,argparse
from scipy.stats import beta
W=np.array([.1,.2,.7]); LO=np.array([.3,.49,.495]); HI=1-LO
EPS=.05; KAP=.04; TOL=.04; ALPHA=.05
GRID=np.linspace(EPS,1-EPS,181)
A=np.array([W]+[W*np.array([(m>>j)&1 for j in range(3)]) for m in range(1,8)])
H=np.array([.5]+[a@LO-KAP for a in A[1:]])
keep=A.sum(axis=1)*EPS<=H+1e-12; A=A[keep];H=H[keep]
AF=np.vstack([W,np.eye(3),-np.eye(3)]); HF=np.r_[.5,LO-TOL,-HI-TOL]
keep=np.sum(np.where(AF>=0,AF*EPS,AF*(1-EPS)),axis=1)<=HF+1e-12; AF=AF[keep];HF=HF[keep]
Q=np.array([[i/20,j/20,(20-i-j)/20] for i in range(1,19) for j in range(1,20-i) if 20-i-j>=1])
METHODS=[('mix_dynamic',0,1),('mix_uniform',0,0),('mix_risk_design',0,2),('mix_full_design',0,3),('peak_dynamic',1,1),('peak_uniform',1,0),('peak_risk_design',1,2),('peak_full_design',1,3)]
SCENARIOS=[('moderate_safe',[.68,.54,.535]),('favourable_shift',[.65,.60,.60]),('adverse_but_safe',[.85,.85,.47]),('negative_safe',[.32,.46,.465]),('risk_null',[.5,.5,.5]),('audit_null',[.85,.85,.495-.04/.7]),('weak_safe',[.595,.51,.505])]
@njit
def design(ph,typ):
    if typ==0:return np.ones(3)/3
    y=ph.copy()
    if W@y<.5:y=1-y
    var=np.maximum(y*(1-y),.04)
    if typ==2:
        q=W*np.sqrt(var);return .95*q/q.sum()+.05/3
    aa,hh=(A,H) if typ==1 else (AF,HF)
    g=np.maximum(aa@y-hh,.008)**2
    best=-1.;qbest=Q[0]
    for q in Q:
        v=1e99
        for m in range(len(hh)):
            den=0.
            for j in range(3):den+=aa[m,j]**2*var[j]/q[j]
            v=min(v,g[m]/(2*den))
        if v>best:best=v;qbest=q
    return .95*qbest+.05/3
@njit
def dual_eval(f,a,h,lam):
    val=-lam*h;slope=-h
    for j in range(3):
        best=1e300;bx=0.
        for k in range(len(GRID)-1):
            z=GRID[k] if a[j]>=0 else GRID[k+1]
            v=f[j,k]+lam*a[j]*z
            if v<best:best=v;bx=z
        val+=best;slope+=a[j]*bx
    return val,slope
@njit
def lower(f,a,h,threshold):
    v,s=dual_eval(f,a,h,0.);best=v
    if best>=threshold or s<=0:return best
    hi=1.
    for _ in range(35):
        v,s=dual_eval(f,a,h,hi);best=max(v,best)
        if best>=threshold or s<=0:break
        hi*=2
    lo=0.
    for _ in range(23):
        mid=(lo+hi)/2;v,s=dual_eval(f,a,h,mid);best=max(v,best)
        if best>=threshold:return best
        if s>0:lo=mid
        else:hi=mid
    return best
@njit
def check(f,aa,hh,threshold):
    for m in range(len(hh)):
        if lower(f,aa[m],hh[m],threshold)<threshold+1e-8:return False
    return True
@njit
def cert(n,k,lg,dg,peak,sign):
    f=np.zeros((3,len(GRID)-1));R=0.;nonempty=0.
    for j in range(3):
        ph=k[j]/n[j] if n[j] else .5
        if sign<0:ph=1-ph
        if peak:
            minval=1e300
            for g in range(len(GRID)):
                minval=min(minval,math.exp(min(lg[j,g],700.)))
            nonempty+=minval
            for g in range(len(GRID)-1):
                if sign>0:lv,rv=lg[j,g],lg[j,g+1];ld,rd=dg[j,g],dg[j,g+1]
                else:lv,rv=lg[j,len(GRID)-1-g],lg[j,len(GRID)-2-g];ld,rd=-dg[j,len(GRID)-1-g],-dg[j,len(GRID)-2-g]
                if ld>=0:f[j,g]=math.exp(min(lv,math.log(6000.)))
                elif rd<=0:f[j,g]=math.exp(min(rv,math.log(6000.)))
        else:
            if n[j]:
                ent=0.
                if ph>0:ent+=ph*math.log(ph)
                if ph<1:ent+=(1-ph)*math.log(1-ph)
                R+=math.log(n[j]+1)+math.lgamma(n[j]+1)-math.lgamma(k[j]+1)-math.lgamma(n[j]-k[j]+1)+n[j]*ent
                q=min(max(ph,EPS),1-EPS)
                nonempty+=n[j]*(ent-ph*math.log(q)-(1-ph)*math.log1p(-q))
                for g in range(len(GRID)-1):
                    q=min(max(ph,GRID[g]),GRID[g+1]);f[j,g]=max(0.,n[j]*(ent-ph*math.log(q)-(1-ph)*math.log1p(-q)))
    threshold=3/ALPHA if peak else math.log(1/ALPHA)+R
    if nonempty>=threshold:return False,False,False
    risk=check(f,A[:1],H[:1],threshold)
    if not risk:return False,False,False
    return True,check(f,A[1:],H[1:],threshold),check(f,AF[1:],HF[1:],threshold)
@njit
def one(stream,coins,peak,typ,cap,step):
    n=np.zeros(3,np.int64);k=np.zeros(3,np.int64);lg=np.zeros((3,len(GRID)));dg=np.zeros_like(lg)
    q=np.ones(3)/3;stops=np.full(3,cap,np.int64);signs=np.zeros(3,np.int64)
    for t in range(cap):
        if t%step==0:
            ph=(k+.5)/(n+1.);q=design(ph,typ) if t>=150 else np.ones(3)/3
        u=coins[t];j=0 if u<q[0] else (1 if u<q[0]+q[1] else 2);x=stream[j,n[j]]
        if peak:
            old=k[j]/n[j] if n[j] else .5
            for g in range(len(GRID)):
                z=GRID[g];v=.26+(old-z)*(x-z);lg[j,g]+=math.log(v/.26);dg[j,g]+=(2*z-old-x)/v
        n[j]+=1;k[j]+=x
        if (t+1)%step!=0 and t+1!=cap:continue
        ph=(k+.5)/(n+1.);s=1 if W@ph>.5 else -1
        r,d,f=cert(n,k,lg,dg,peak,s)
        if r and signs[0]==0:signs[0]=s;stops[0]=t+1
        if d and signs[1]==0:signs[1]=s;stops[1]=t+1
        if f and signs[2]==0:signs[2]=s;stops[2]=t+1
        if np.all(signs!=0):break
    return stops,signs
@njit
def run(streams,coins,peak,typ,cap,step):
    r=len(streams);st=np.empty((r,3),np.int64);sg=np.empty_like(st)
    for i in range(r):st[i],sg[i]=one(streams[i],coins[i],peak,typ,cap,step)
    return st,sg

def interval(k,n):return (0 if k==0 else beta.ppf(.025,k,n-k+1),1 if k==n else beta.ppf(.975,k+1,n-k))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--rep',type=int,default=200);ap.add_argument('--cap',type=int,default=4000);ap.add_argument('--step',type=int,default=50);ap.add_argument('--out',default='/mnt/data/stage7_results.csv');ap.add_argument('--paths',default='/mnt/data/stage7_paths.npz');args=ap.parse_args()
    rng=np.random.default_rng(20261206);rows=[];saved={}
    for name,p0 in SCENARIOS:
        p=np.array(p0);streams=(rng.random((args.rep,3,args.cap))<p[None,:,None]).astype(np.int8);coins=rng.random((args.rep,args.cap))
        for method,peak,typ in METHODS:
            st,sg=run(streams,coins,peak,typ,args.cap,args.step);saved[name+'__'+method]=np.stack([st,sg])
            for obj,col in [('risk',0),('directional',1),('full',2)]:
                s=sg[:,col];t=st[:,col];delta=W@p-.5;vp=W@np.maximum(LO-p,0);vm=W@np.maximum(p-HI,0);gp=delta>1e-10;gm=delta<-1e-10
                if obj=='directional':gp&=vp<KAP-1e-10;gm&=vm<KAP-1e-10
                if obj=='full':ok=np.all(p>LO-TOL+1e-10)&np.all(p<HI+TOL-1e-10);gp&=ok;gm&=ok
                correct=int(np.sum(((s==1)&gp)|((s==-1)&gm)));wrong=int(np.sum(s!=0))-correct;lo,hi=interval(wrong,args.rep)
                rows.append(dict(scenario=name,method=method,objective=obj,rep=args.rep,cap=args.cap,correct=correct,wrong=wrong,abstain=int(np.sum(s==0)),mean_cost=float(t.mean()),cost_se=float(t.std(ddof=1)/np.sqrt(args.rep)),wrong_lo=lo,wrong_hi=hi,delta=delta,vplus=vp,vminus=vm))
            print(name,method,rows[-2],flush=True)
        with open(args.out,'w') as f:wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
        np.savez_compressed(args.paths,**saved)
if __name__=='__main__':main()
