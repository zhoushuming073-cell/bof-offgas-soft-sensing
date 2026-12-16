"""Exact audit of breach decisions from decimal moments, without computing a root.
Usage: python3 -B exact_arbiter.py PATH/TO/adaptive_panel
Independent of study.py; only standard-library modules.
"""
from functools import cmp_to_key, cache
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from itertools import combinations
from collections import defaultdict
import csv,sys
if not __debug__:raise RuntimeError("assertions required")
def sign(x):return (x>0)-(x<0)
def rad_sign(x,y,d):
    """Sign(x+y*sqrt(d)), integers, d>=0, including exact cancellations."""
    if not y or not d:return sign(x)
    if not x or sign(x)==sign(y):return sign(y)
    return sign(x)*sign(x*x-y*y*d)

class Exact:
    def __init__(self,b,a,q,c):
        # Clear denominators by a common positive scale; this scales the
        # regret objective but not its optimum or any cap.
        B,A,Q=([F(v) for v in vs] for vs in (b,a,q))
        c=F(c)
        assert len(B)==len(A)==len(Q)>1 and c>=0
        assert all(u>=0 and w>0 and v*v<=u*w for u,v,w in zip(B,A,Q))
        L=lcm(*(v.denominator for v in B+A+Q))*c.denominator
        U=[int(L*c*v) for v in B];self.A=A=[int(L*v) for v in A];self.Q=Q=[int(L*v) for v in Q]
        n=len(A)
        peak=[F(0) if a<=0 else F(2*a-q) if a>=q else F(a*a,q) for a,q in zip(A,Q)]
        self.tab=[]
        for i in range(n):
            if Q[i]-2*A[i]<=U[i]:continue # cap=1
            d=A[i]**2+U[i]*Q[i]
            def le(z,t):
                # Sign of z+t*s_i with rational z, integer t.
                Z=z*Q[i]+t*A[i]
                return rad_sign(Z.numerator,t*Z.denominator,d)
            c0=A[i]<=0 and not U[i]
            active=[];smaller=[];up=[]
            for j in range(n):
                # Using Q_i s_i^2=2 A_i s_i+U_i, store Q_i*regret.
                z=peak[j]*Q[i]+Q[j]*U[i];t=2*(Q[j]*A[i]-A[j]*Q[i])
                active.append((z,t))
                smaller.append((A[j]<=0 and not U[j]) if c0 else le(Q[j]*U[i]-Q[i]*U[j],t)>=0)
                up.append(le(-A[j],Q[j])<0)
            def cmp(j,v):
                z,t=active[j];a,b=active[v]
                return le(z-a,t-b) or (up[v]-up[j])
            order=sorted(range(n),key=cmp_to_key(cmp))
            ranks=[order.index(j) for j in range(n)]
            self.tab.append((i,d,smaller,up,ranks,le(1,-2)>0))
    def classify(self,C):
        """Outputs counts for all published rules and rank-one breached unit mask."""
        A,Q=self.A,self.Q
        a=sum(A[j] for j in C);q=sum(Q[j] for j in C)
        adv=sum(A[j]<=0 for j in C)
        v=[0]*9
        mask=0
        for i,d,smaller,up,ranks,half in self.tab:
            if i in C:continue
            pooled=rad_sign(a*Q[i]-q*A[i],-q,d)>0
            fitted=up[max(C,key=ranks.__getitem__)]
            hit=sum(smaller[j] for j in C)
            v[1]+=half;v[2]+=1;v[3]+=pooled;v[4]+=fitted
            v[5]+=(not hit);v[6]+=pooled and not hit
            v[7]+=fitted and not hit
            v[8]+=fitted and hit<(1+int(adv==3))
            if fitted and not hit:mask|=1<<i
        return tuple(v),mask

rules=('off','half','full','mean','mm','cap','cap_mean','rank1','1112')
def run(root):
    def rows(p):
        with (root/p).open(encoding='utf8') as f:return list(csv.DictReader(f))
    tables=defaultdict(list)
    for f in ['evidence/'+n+'.csv' for n in ('air_moments','mox_moments','london_moments','london_converted')]+['inputs/historical.csv','stratified/outputs/rouen_moments.csv']:
        for e in rows(f):
            if e.get("domain","T")=="T":tables[e["panel"]].append(e)
    @cache
    def law(p,c):
        z=tables[p]
        return Exact(*([v[key] for v in z] for key in ('B','A','Q')),c)
    @cache
    def design(p,c,k,kind):
        n=len(tables[p]);m=(n+1)//2
        Cs=[tuple(range(k))] if kind=='prefix' else combinations(range(n),k)
        return [law(p,c).classify(C) for C in Cs if kind!='quota' or sum(i<m for i in C)==2]
    for f in ['results/performance.csv','stratified/outputs/quota_performance.csv']:
        rr=rows(f)
        for e in rr:
            ix=rules.index(e['rule'])
            z=[t[ix] for t,mask in design(e['panel'],e['c'],int(e.get('k',4)),e['design'].replace('uniform','pooled'))]
            assert (len(z),sum(z),sum(v>0 for v in z),sum(v>=int(e['h']) for v in z))==tuple(int(e[u]) for u in ['draws','breaches','any','tail']),e
        print('exact replay counts',f,len(rr))
    for f in ['results/empirical_tails.csv','stratified/outputs/quota_bounds.csv']:
        rr=rows(f)
        for e in rr:
            r=e.get('ranking',e.get('map'));ix=8 if r=='1112' else 7
            z=[t[ix] for t,mask in design(e['panel'],e['c'],int(e.get('k',4)),e.get('design','pooled'))]
            value=sum(z) if e.get('endpoint')=='mean' else sum(v>=int(e['h']) for v in z)
            assert value==int(e.get('empirical',e.get('observed'))),(e,value)
        print('exact empirical tails/means',f,len(rr))
    rr=rows('results/ordered_sensitivity.csv')
    for e in rr:
        z=design(e['panel'],'0.01',int(e['k']),'prefix')[0][0][7]
        assert z==int(e['breaches']),e
    print('exact chronological splits',len(rr))
    for code,exp in [('BC',[(10,10),(8,8),(5,5),(1,1)]),('CB',[(4,4),(1,2)])]:
        p,q=code+"_CO",code+"_CO2"
        assert [r['unit'] for r in tables[p]]==[r['unit'] for r in tables[q]]
        paired=list(zip(design(p,'0.01',2,'pooled'),design(q,'0.01',2,'pooled')))
        got=[(sum(max(v[7],w[7])>=h for (v,_),(w,_) in paired),sum((a|b).bit_count()>=h for (_,a),(_,b) in paired)) for h in range(1,len(exp)+1)]
        assert got==exp
        print('paired U,H',code,got)
    print('exact check PASS')
def regression():
    # A false equality under binary64 cap comparison:
    c=F(1,100)
    e=Exact([F(1,4),25],[F(1,2),-F(1,2**56)],[1,1],c)
    assert e.classify((0,))[0][7]==1
    from math import hypot,sqrt
    a=-2**-56
    s=float(c)*25/(hypot(a,sqrt(float(c)*25))-a)
    assert s==0.5
    margin=F(1,4)-F(a)-25*c
    assert margin>0
    print('regression: binary64 cap == 0.5 but true excess',margin,'>0')
    # A true tie and zero-safe interval must not be called a breach.
    for a in (0,F(1,2**56)):
        assert Exact([F(1,4),25],[F(1,2),a],[1,1],c).classify((0,))[0][7]==0
    assert Exact([0,0],[0,0],[1,1],0).classify((0,))[0][7]==0
    assert Exact([1,0],[1,0],[1,1],0).classify((0,))[0][7]==1
if __name__=='__main__':
    regression()
    run(Path(sys.argv[1]))
