"""Stage 8: evidence optimization and continuous KL design; synthetic Bernoulli only."""
import numpy as np, math, csv, argparse
from numba import njit
from pathlib import Path
from stage7_finite_sample import A,H,W,LO,HI,EPS,SCENARIOS,design as gaussian,run as peak_run
FLOOR=.05/3; ALPHA=.05
@njit
def kl(p,q):
    v=0.
    if p>0:v+=p*math.log(p/q)
    if p<1:v+=(1-p)*math.log((1-p)/(1-q))
    return max(v,0.)
@njit
def clip(p):return min(max(p,EPS),1-EPS)
@njit
def proj_at(p,x,a,lam):
    q=np.empty(3)
    for j in range(3):
        if a[j]==0:q[j]=clip(p[j]);continue
        if x[j]<=0:q[j]=EPS;continue
        t=lam*a[j]/x[j]
        q[j]=clip(2*p[j]/(1+t+math.sqrt((1-t)**2+4*t*(1-p[j]))))
    return q
@njit
def proj(p,x,a,h):
    q=proj_at(p,x,a,0.)
    if a@q<=h:
        v=0.
        for j in range(3):v+=x[j]*kl(p[j],q[j])
        return q,v,v
    lo=0.;hi=1.
    while a@proj_at(p,x,a,hi)>h and hi<1e15:hi*=2
    for _ in range(42):
        t=(lo+hi)/2;q=proj_at(p,x,a,t)
        if a@q>h:lo=t
        else:hi=t
    q=proj_at(p,x,a,hi);upper=0.
    for j in range(3):upper+=x[j]*kl(p[j],q[j])
    lower=upper+hi*(a@q-h)
    return q,max(0.,lower-1e-10*(1+upper)),upper
@njit
def mininfo(p,x):
    best=1e99; up=1e99;cut=np.zeros(3)
    for m in range(len(H)):
        q,l,u=proj(p,x,A[m],H[m]);best=min(best,l)
        if u<up:
            up=u
            for j in range(3):cut[j]=kl(p[j],q[j])
    return best,up,cut
@njit
def lp3(cuts,n):
    G=np.zeros((n+3,3));h=np.zeros(n+3)
    G[0,0]=-1;h[0]=-FLOOR;G[1,1]=-1;h[1]=-FLOOR;G[2,0]=1;G[2,1]=1;h[2]=1-FLOOR
    for i in range(n):
        d=cuts[i];G[i+3,0]=d[2]-d[0];G[i+3,1]=d[2]-d[1];G[i+3,2]=1;h[i+3]=d[2]
    best=-1e99;ans=np.ones(3)/3
    for i in range(n+1):
      for j in range(i+1,n+2):
       for k in range(j+1,n+3):
        a,b,c=G[i],G[j],G[k]
        u=np.cross(b,c);v=np.cross(c,a);z=np.cross(a,b);det=a@u
        if abs(det)<1e-12:continue
        x=(h[i]*u+h[j]*v+h[k]*z)/det
        if x[2]<=best:continue
        if np.max(G@x-h)>1e-8:continue
        best=x[2];ans[0]=x[0];ans[1]=x[1];ans[2]=1-x[0]-x[1]
    return ans,best
@njit
def exact_design(ph):
    p=np.minimum(np.maximum(ph,EPS),1-EPS)
    if W@p<.5:p=1-p
    if np.min(A@p-H)<=1e-6:return gaussian(ph,1),-1.,0
    q=gaussian(ph,1);low,up,cut=mininfo(p,q)
    scale=max(low,1e-12);cuts=np.zeros((31,3));cuts[0]=cut/scale
    best=low;bestq=q.copy();gap=1.
    for i in range(1,31):
        q,ub=lp3(cuts,i);ub*=scale
        low,up,cut=mininfo(p,q)
        if low>best:best=low;bestq=q.copy()
        gap=max(0.,(ub-best)/max(ub,1e-12))
        if gap<=.005:return bestq,gap,i
        cuts[i]=cut/scale
    return bestq,gap,30
@njit
def logmix(n,k,a):
    R=0.;ph=np.empty(3)
    for j in range(3):
        ph[j]=k[j]/n[j] if n[j] else .5
        lmax=0.
        if k[j]>0:lmax+=k[j]*math.log(ph[j])
        if n[j]>k[j]:lmax+=(n[j]-k[j])*math.log1p(-ph[j])
        lm=math.lgamma(k[j]+a)+math.lgamma(n[j]-k[j]+a)-math.lgamma(n[j]+2*a)-2*math.lgamma(a)+math.lgamma(2*a)
        R+=lmax-lm
    return ph,R
@njit
def mix_test(n,k):
    ph,r1=logmix(n,k,1.);_,rj=logmix(n,k,.5)
    s=1 if W@ph>.5 else -1;p=ph if s==1 else 1-ph
    low,up,cut=mininfo(p,n.astype(np.float64));minfit=0.
    for j in range(3):minfit+=n[j]*kl(p[j],clip(p[j]))
    t1=math.log(1/ALPHA)+r1;tj=math.log(1/ALPHA)+rj
    return s if low>=t1+1e-8 and minfit<t1 else 0,s if low>=tj+1e-8 and minfit<tj else 0,r1,rj
@njit
def factors(p,prob,a,h):
    q,_,_=proj(p,prob,a,h)
    coeff=prob*(p-q)/(q*(1-q));const=np.sum(prob*(1-p)/(1-q))
    v=np.full(3,EPS);rem=h-a@v
    order=np.argsort(np.where(a>0,coeff/np.maximum(a,1e-100),1e99))
    for jj in range(2,-1,-1):
        j=order[jj]
        if coeff[j]<=0:continue
        if a[j]==0:v[j]=1-EPS
        else:
            d=min(1-2*EPS,max(rem,0.)/a[j]);v[j]+=d;rem-=d*a[j]
    norm=max(1.,const+coeff@v)+1e-12
    return np.log(p/q/norm),np.log((1-p)/(1-q)/norm)
@njit
def one(stream,coins,cap,step,design_step,typ):
    n=np.zeros(3,np.int64);k=np.zeros(3,np.int64);prob=np.ones(3)/3
    stop=np.full(3,cap,np.int64);sign=np.zeros(3,np.int64)
    wealth=np.zeros((2,len(H)));l1=np.zeros((2,len(H),3));l0=np.zeros_like(l1)
    gap_sum=0.;gap_max=0.;ng=0;fallback=0;iters=0;rc=0.;rjc=0.;rnum=0
    for t in range(cap):
        if t>=150 and (t-150)%design_step==0:
            ph=(k+.5)/(n+1.)
            if typ==0:prob=gaussian(ph,1)
            else:
                prob,gap,it=exact_design(ph)
                if gap>=0:gap_sum+=gap;gap_max=max(gap,gap_max);ng+=1;iters+=it
                else:fallback+=1
        if t%step==0:
            ph=np.minimum(np.maximum((k+.5)/(n+1.),EPS),1-EPS)
            for d in range(2):
                p=ph if d==0 else 1-ph
                for m in range(len(H)):
                    if A[m]@p>H[m]:l1[d,m],l0[d,m]=factors(p,prob,A[m],H[m])
                    else:l1[d,m]=0.;l0[d,m]=0.
        u=coins[t];j=0 if u<prob[0] else (1 if u<prob[0]+prob[1] else 2)
        x=stream[j,n[j]];n[j]+=1;k[j]+=x
        for m in range(len(H)):
            wealth[0,m]+=l1[0,m,j] if x else l0[0,m,j]
            wealth[1,m]+=l1[1,m,j] if not x else l0[1,m,j]
        if (t+1)%step!=0 and t+1!=cap:continue
        s1,sj,r1,rj=mix_test(n,k)
        if t+1==min(4000,cap):rc=r1;rjc=rj;rnum=1
        if s1 and sign[0]==0:sign[0]=s1;stop[0]=t+1
        if sj and sign[1]==0:sign[1]=sj;stop[1]=t+1
        plus=np.min(wealth[0])>=math.log(2/ALPHA);minus=np.min(wealth[1])>=math.log(2/ALPHA)
        if plus!=minus and sign[2]==0:sign[2]=1 if plus else -1;stop[2]=t+1
        if np.all(sign!=0) and t+1>=min(4000,cap):break
    return stop,sign,np.array([gap_sum,gap_max,ng,fallback,iters,rc,rjc,rnum])
@njit
def run(streams,coins,cap,step,design_step,typ):
    r=len(streams);st=np.empty((r,3),np.int64);sg=np.empty_like(st);diag=np.zeros((r,8))
    for i in range(r):st[i],sg[i],diag[i]=one(streams[i],coins[i],cap,step,design_step,typ)
    return st,sg,diag

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--rep',type=int,default=60);ap.add_argument('--cap',type=int,default=12000);ap.add_argument('--seed',type=int,default=20261207);ap.add_argument('--design-step',type=int,default=500);ap.add_argument('--peak',action='store_true');args=ap.parse_args()
    out=Path(__file__).parent;rng=np.random.default_rng(args.seed);rows=[];diags=[];paths={}
    budgets=sorted(set([b for b in (1000,2000,4000,6000,8000,12000) if b<=args.cap]+[args.cap]))
    for name,p0 in SCENARIOS:
        p=np.array(p0);streams=(rng.random((args.rep,3,args.cap))<p[None,:,None]).astype(np.int8);coins=rng.random((args.rep,args.cap))
        delta=W@p-.5;vp=W@np.maximum(LO-p,0);vm=W@np.maximum(p-HI,0);truth=1 if delta>1e-10 and vp<.04-1e-10 else -1 if delta<-1e-10 and vm<.04-1e-10 else 0
        def add(tag,ev,st,sg):
            for cap in budgets:
                s=np.where(st<=cap,sg,0);cost=np.minimum(st,cap);correct=int(np.sum((s==truth)&(s!=0)));wrong=int(np.sum((s!=truth)&(s!=0)));rows.append(dict(scenario=name,design=tag,evidence=ev,cap=cap,rep=args.rep,correct=correct,wrong=wrong,abstain=args.rep-correct-wrong,mean_cost=cost.mean(),delta=delta,vplus=vp,vminus=vm))
        for typ in range(2):
            tag=('gaussian','kl')[typ];st,sg,d=run(streams,coins,args.cap,50,args.design_step,typ);paths[name+'__'+tag]=np.stack([st,sg]);diags.append(dict(scenario=name,design=tag,solves=int(d[:,2].sum()),fallback=int(d[:,3].sum()),mean_gap=d[:,0].sum()/max(1,d[:,2].sum()),max_gap=d[:,1].max(),mean_iterations=d[:,4].sum()/max(1,d[:,2].sum()),regret_uniform=d[:,5].sum()/max(1,d[:,7].sum()),regret_jeffreys=d[:,6].sum()/max(1,d[:,7].sum())))
            for j,ev in enumerate(('uniform_beta','jeffreys','directed')):add(tag,ev,st[:,j],sg[:,j])
            print(name,tag,'4000',[(r['evidence'],r['correct'],r['wrong'],r['mean_cost']) for r in rows if r['scenario']==name and r['design']==tag and r['cap']==4000],diags[-1],flush=True)
        if args.peak:
            st,sg=peak_run(streams,coins,1,1,args.cap,50);paths[name+'__peak']=np.stack([st[:,1:2],sg[:,1:2]]);add('gaussian50','peak',st[:,1],sg[:,1]);print(name,'peak',[(r['cap'],r['correct'],r['wrong'],r['mean_cost']) for r in rows if r['scenario']==name and r['evidence']=='peak'],flush=True)
        for suffix,data in [('results',rows),('diagnostics',diags)]:
            with open(out/f'stage8_{suffix}_{args.seed}.csv','w') as f:wr=csv.DictWriter(f,fieldnames=list(data[0]));wr.writeheader();wr.writerows(data)
        np.savez_compressed(out/f'stage8_paths_{args.seed}.npz',**paths)
if __name__=='__main__':main()
