"""Second implementation, no project modules imported.
Usage: python3 -B independent.py PATH/TO/adaptive_panel
Requires NumPy and Python>=3.10. Never run with -O.
"""
from functools import cache
from pathlib import Path
from itertools import combinations, permutations, product
from collections import defaultdict
from math import comb
from fractions import Fraction as F
import csv, json, sys
ROOT = Path(sys.argv[1])
if not __debug__: raise RuntimeError("assertions must be enabled")
def rows(p):
    with (ROOT/p).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))
def readjson(p): return json.loads((ROOT/p).read_text(encoding='utf-8'))

def locate(C,w,r,zero):
    # C sorted zero-based, j below is one-based, V is a count.
    a=sum(w[i]=='D' for i in C)
    if not r or a==len(C) or (zero and r<=a): return 0
    j=min(r,max(j for j,i in enumerate(C,1) if w[i]=='P'))
    return C[j-1]+1-j

@cache
def contribution(n,k,i,x,z,y):
    # Pivot is a selected unit at index i (0-based). x D before, z D on,
    # y D after. Determine j=min(chosen rank,rank of last selected P).
    out=defaultdict(int)
    for t in range(k):
        if i<t or n-1-i<k-1-t: continue
        j=t+1
        for p in range(t+1):
            for q in range(k-t):
                ways=comb(x,p)*comb(i-x,t-p)*comb(y,q)*comb(n-1-i-y,k-j-q)
                if not ways: continue
                a=p+q+z
                if a==k: continue
                if q<k-j: out[a,j,j,i-t]+=ways
                elif not z: out[a,j,k,i-t]+=ways
    return tuple((a,j,top,v,m) for (a,j,top,v),m in out.items() if v)

@cache
def best(n,k,ranks,h,zero,d=None):
    if d is None: return max(best(n,k,ranks,h,zero,d0) for d0 in range(n+1))
    @cache
    def rec(i,x):
        if i==n: return 0
        top=-1
        for z in (0,1):
            if zero and z!=int(i<d): continue
            y=d-x-z
            if not 0<=y<=n-i-1: continue
            add=sum(m*(v if h==0 else int(v>=h)) for a,j,t,v,m in contribution(n,k,i,x,z,y)
                    if j<=ranks[a]<=t and (not zero or ranks[a]>a))
            top=max(top,rec(i+1,x+z)+add)
        return top
    return rec(0,0)

def original():
    cnt=0
    for f in ('results/certificates.csv','results/tails.csv','results/rank_two_atoms.csv'):
        for row in rows(f):
            n,k=int(row['n']),int(row['k'])
            h=0 if row.get('metric')=='mean' else int(row['h'])
            ranks=tuple(map(int,row['map']))+(0,)
            zero=row.get('tolerance')=='zero'
            num=int(row.get('numerator',row.get('count')))
            den=int(row.get('denominator',row.get('total')))
            d=int(row.get('worst_d',row.get('d')))
            w=row.get('witness',row.get('word'))
            assert len(w)==n and w.count('D')==d and (not zero or 'PD' not in w)
            assert den==comb(n,k)*(1 if h else n-k)
            value=best(n,k,ranks,h,zero,d if row.get('information')=='oracle_d' else None)
            assert value==num,(row,value)
            if best(n,k,ranks,h,zero,d)!=value:raise RuntimeError(row)
            cnt+=1
        print('Selected-pivot maxima',f,len(rows(f)))
    assert cnt==1944
    valid=[]
    for r in product(range(5),repeat=4):
        out=best(24,4,r+(0,),8,False)
        if 5*out<=comb(24,4):valid.append(r)
    assert valid==list(product(range(2),repeat=4))
    print('625 tables, 16 and only 16 binary feasible')

def signs():
    trials=0
    n=6
    for gamma in (F(2),F(5,2),F(2001,1000)):
        zero=gamma==2
        beta=gamma-2 if not zero else F(1)
        c=(gamma-1)**2-1
        q=[F(v*v) for v in (1,3,2,1,2,3)]
        for w in map(''.join,product('DP',repeat=n)):
            if zero and 'PD' in w: continue
            cap=[F(1,2)]*n
            for i in reversed(range(n-1)):
                cap[i]=cap[i+1]**2/(8*gamma**2*max(q)*(1+2/beta))
            if zero: cap=[F(0) if t=='D' else s for t,s in zip(w,cap)]
            th=[s/gamma if t=='P' else (-1 if zero else -s/beta) for t,s in zip(w,cap)]
            for i in range(n):
                assert cap[i]**2-2*cap[i]*th[i]==c*th[i]**2
                assert (th[i]>0)==(w[i]=='P')
            for k in range(1,n):
                for C in combinations(range(n),k):
                    # Consult exact right derivative of maximum regret, not
                    # rank position, to test whether minimizer exceeds pivot.
                    right=[]
                    for i in range(n):
                        if i in C:continue
                        x=cap[i]
                        loss,der=max((q[j]*((x-th[j])**2-min(0,th[j])**2),q[j]*(x-th[j])) for j in C)
                        right.append((x,der<0))
                    for r in range(k+1):
                        roof=cap[C[r-1]] if r else 0
                        got=sum(up and roof>x for x,up in right)
                        assert got==locate(C,w,r,zero),(C,w,r,gamma,got)
                        trials+=1
    print('Exact rational minimax checks',trials)

def first():
    done=0
    for n in range(3,11):
        for k in range(2,n):
            # Empty tables accumulate direct counts of all values V.
            maxima=[[0]*(n-k+1) for _ in range(k)]
            Cs=list(combinations(range(n),k))
            for w in map(''.join,product('DP',repeat=n)):
                counts=[[0]*(n-k+1) for _ in range(k)]
                for C in Cs:
                    positives=[j for j,i in enumerate(C,1) if w[i]=='P']
                    if not positives:continue
                    for b in range(1,k):
                        j=min(b+int(len(positives)==1),positives[-1])
                        counts[b][C[j-1]+1-j]+=1
                for b in range(1,k):
                    acc=0
                    for h in range(n-k,0,-1):
                        acc+=counts[b][h]
                        maxima[b][h]=max(maxima[b][h],acc)
            for b in range(1,k):
                for h in range(1,n-k+1):
                    H=h+b-1; L=n-H-1; ell=k-b-1
                    tb=sum(comb(H,s)*comb(n-H,k-s) for s in range(b))
                    delta=max(comb(H,b)*comb(j,ell)*(L-j)-sum(comb(H,s)*comb(j,k-s) for s in range(b)) for j in range(ell,L+1))
                    assert delta>0 and tb+delta==maxima[b][h]
                    done+=1
    print('First-relaxation complete brute force 3<=n<=10',done)

def paired():
    cases=0
    for n in range(2,8):
        for k in range(1,n):
            C=[sum(1<<i for i in s) for s in combinations(range(n),k)]
            def fields(order):
                sets=[]
                for s in C:
                    f=0; picked=[]
                    for i in order:
                        if (1<<i)&s:picked.append(f)
                        else:f|=1<<i
                    sets.append(picked)
                return sets
            L=fields(range(n));N=len(C)
            for order in permutations(range(n)):
                R=fields(order)
                ds=[ [ [0]*(n-k+1) for _ in range(k)] for _ in range(k)]
                u=[0]*(n-k+1)
                for l,r in zip(L,R):
                    u[max(l[0].bit_count(),r[0].bit_count())]+=1
                    for b,a in enumerate(l):
                        for j,f in enumerate(r):
                            ds[b][j][(a|f).bit_count()]+=1
                rev=order==tuple(range(n-1,-1,-1))
                for h in range(1,n-k+1):
                    bound=2*comb(n-h,k)-comb(max(0,n-2*h),k)
                    assert sum(u[h:])<=bound and (not rev or sum(u[h:])==bound)
                    for b,j in product(range(k),repeat=2):
                        z=b+j+2
                        top=N if z>k else sum(comb(h+z-1,t)*comb(n-h-z+1,k-t) for t in range(z))
                        actual=sum(ds[b][j][h:])
                        assert actual<=top and (not rev or actual==top)
                        cases+=1
    print('Paired H, all orders, ranks, tails through n=7',cases)

"""Independent integer certificate checks; Python 3.11+, NumPy."""
from fractions import Fraction as F
from math import comb,prod
from itertools import combinations,combinations_with_replacement
from collections import Counter
import numpy as np
from decimal import Decimal, localcontext
def lpverify(costs,free,capped,game):
    levels,capacity=zip(*sorted(Counter(costs).items()))
    stacks=tuple(range(len(levels)))
    def kinds(k):
        out=[]
        for inds in combinations_with_replacement(stacks,k):
            if all(inds.count(v)<=capacity[v] for v in set(inds)):
                out.append(tuple(inds.count(v) for v in stacks))
        return sorted(out)
    C,T=map(kinds,[4,8])
    mult=[prod(comb(i,j) for i,j in zip(capacity,c)) for c in C]
    price=[sum(i*j for i,j in zip(levels,c)) for c in C]
    assert len(C)==1428 and len(T)==23037 and sum(mult)==10626
    extras=[free,capped,game["572"],game["573"]]
    def read(pairs,n):
        d=dict(pairs)
        assert len(d)==len(pairs) and all(0<=i<n and z>0 and isinstance(z,int) for i,z in pairs)
        return [d.get(i,0) for i in range(n)]
    AA=[read(x['per_subset'],len(C)) for x in extras]
    BB=[read(x['dual'] if 'dual' in x else x['adversary'],len(T)) for x in extras]
    assert max(mult)*max(map(sum,AA+BB))<2**63
    # Column construction by at most four nonzero draw multiplicities.
    M=np.empty((len(T),len(C)),dtype=np.int16)
    unused=np.array(capacity)-np.array(T)
    for ix,c in enumerate(C):
        col=M[:,ix]; col.fill(1)
        for v,s in enumerate(c):
            if s:
                col *= np.array([comb(m,s) for m in range(capacity[v]+1)],dtype=np.int16)[unused[:,v]]
    assert (M.sum(axis=1)==comb(16,4)).all()
    worst=(M@np.array(AA,np.int64).T).max(axis=0)
    reply=np.array(BB,np.int64)@M
    for l,(a,b,cap) in enumerate(zip(AA,BB,(664,573,572,573))):
        assert all(z==0 or cost<=cap for z,cost in zip(a,price))
        total=sum(t*z for t,z in zip(mult,a))
        risk=F(int(worst[l]),total)
        if l<2:
            S=extras[l]['dual_divisor']
            low=min(w+F(int(v),d*S) for v,d,w in zip(reply[l],mult,price) if w<=cap)-F(sum(b),5*S)
            high=F(sum(t*z*w for t,z,w in zip(mult,a,price)),total)
            assert risk<=F(1,5) and 0<=high-low<F(2,10**6)
        else:
            low=min(F(int(v),d*sum(b)) for v,d,w in zip(reply[l],mult,price) if w<=cap)
            high=risk
            assert 0<=high-low<F(1,10**7)
            if cap==572: assert low==F(1200815671415,5999999999994)>F(1,5)
            else: assert high==F(1658399051,8333333333)<F(1,5)
        print('mean' if l<2 else 'game',cap, 'LB,UB',str(low),str(high), 'decimals',float(low),float(high),'risk',str(risk),'support',sum(t for z,t in zip(a,mult) if z))
    ws=sorted(costs)
    Cst=[sum(c) for c in combinations(ws,4)]
    bad=[sum(c) for c in combinations(ws[:-8],4)]
    eligible=[];binding=[]
    for lim in sorted(set(Cst)):
        n=sum(v<=lim for v in Cst); f=sum(v<=lim for v in bad)
        if f*5<=n: eligible.append(lim)
        lhs=F(sum(v for v in Cst if v<=lim),n)+F(85715641,156865)*(F(f,n)-F(1,5))
        assert lhs>=F(890165143,1568650)
        if lhs==F(890165143,1568650):binding.append(lim)
    assert min(eligible)==646 and binding==[597,664] and len(set(Cst))==253
    print('all ceilings OK')

def stratified():
    def calc(n,m,h):
        # Direct subset test, not binomial formula: canonical blocks
        # first h D, pivot P, then residual populations D/P.
        draws=[sum(1<<i for i in c) for c in combinations(range(n),4)]
        small=(1<<m)-1;ix=[(c&small).bit_count() for c in draws]
        den=[ix.count(j) for j in range(5)]
        def block(i,j):return ((1<<j)-1)<<i
        allrows=[];fixed=[]
        for a in range(max(0,h-(n-m)),min(h,m)+1):
            J=block(0,a)|block(m,h-a)
            base=[0]*5
            for C,j in zip(draws,ix):
                if not C&J:base[j]+=1
            fixed.append(base)
            for group in (0,1):
                p=a if group==0 else m+h-a
                if p>=(m if group==0 else n):continue
                pa=a+int(group==0);pb=h-a+int(group==1)
                for da,db in product(range(m-pa+1),range(n-m-pb+1)):
                    D=J|block(pa,da)|block(m+pb,db)
                    row=[0]*5
                    for C,j in zip(draws,ix):
                        d=(C&D).bit_count()
                        if d==4: continue
                        if not C&J or (d==3 and (C&J).bit_count()==1 and not (C&(1<<p))):row[j]+=1
                    allrows.append(row)
        return den,fixed,allrows
    cc={}
    for v in rows('stratified/outputs/quota_design.csv'):
        n,h=int(v['n']),int(v['original_h'])
        if n not in cc:cc[n]=calc(n,(n+1)//2,h)
        den,fixed,signed=cc[n]
        calcrow=(lambda z:F(z[2],den[2])) if v['design']=='quota' else (lambda z:F(sum(z),sum(den)))
        assert F(v['rank1_at_h'])==max(map(calcrow,fixed))
        assert F(v['first_relaxation_at_h'])==max(map(calcrow,signed))
    print('10 pooled/quota designs: both fixed and signed hazards confirmed')
    band=readjson('recovery/band.json')
    den,fixed,allrows=calc(24,7,8)
    assert len(allrows)==744 and len(set(map(tuple,allrows)))==709
    w=band['weights'];Z=sum(a*b for a,b in zip(den,w))
    score=lambda r:F(sum(a*b for a,b in zip(r,w)),Z)
    assert max(map(score,allrows))==F(1,3)
    A=band['constraints'];y=[F(t) for t in band['multipliers']]
    eta=F(band['intercept'])
    assert all(r in allrows and score(r)==F(1,3) for r in A) and min(y)>0
    for j in range(5):
        assert eta+sum(m*r[j] for m,r in zip(y,A))/den[j]==j
    assert F(sum(j*w[j]*den[j] for j in range(5)),Z)==eta+sum(y)/3==F(36358979999,29612086932)
    print('744 two-band allocations; exact primal-dual signed lottery confirmed')

if __name__=='__main__':
    original();signs();first();paired();stratified()
    costs=[int(r['paired_records']) for r in rows('recovery/air_mask.csv')]
    assert costs==[int(r['n']) for r in rows('evidence/air_moments.csv')]
    lpverify(costs,*[readjson('recovery/'+f+'.json') for f in ['primal_dual','limited_primal_dual','hard_game']])
    print("PASS")
