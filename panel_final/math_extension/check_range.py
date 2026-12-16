"""Exact witnesses and finite grids for the dynamic-range research note.
Usage: python3 -B check_range.py ; needs exact_arbiter.py in ../math_check/
Only standard-library dependencies. No project code is run.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb, lcm
from pathlib import Path
from functools import cache
import sys
if not __debug__:raise RuntimeError("assertions required")

def params(a):
    beta=(a-1)**2/(2*a); gamma=beta+2; rho=a-1
    M=max(F(1),rho)
    K=2*gamma*(beta+gamma)*M/beta
    assert rho**2==2*beta*(rho+1) and beta<M<K
    return beta,gamma,rho,M,K

def formula(n,k,h,beta,rho,M,K,R):
    T=comb(n-h,k);L=n-h-1
    if R<=beta:return 0,'off',0
    if k==2:
        if R<=rho:return T,'base',0
        return T+h*L,'two',0
    if R<=M:return T,'base',0
    mid=R<=K
    value,j=max((T+h*comb(j,k-2)*(L-j)-comb(j+int(mid),k),j) for j in range(k-2,L+1))
    return value,('mid' if mid else 'top'),j

def build(n,k,h,params,R):
    beta,gamma,rho,M,K=params
    value,mode,j=formula(n,k,h,beta,rho,M,K,R)
    L=n-h-1
    if mode=='off':vs=[F(1)]*n
    elif mode=='base':vs=[F(-1)]*h+[R]*(n-h)
    elif mode=='two':vs=[F(-1)]*(h+1)+[R]*L
    elif mode=='mid':
        a=F(2)
        while a*a>=R or R*R<=2*beta*a*(R+a*a):a=(a+1)/2
        vs=[F(-1)]*h+[-a]+[-a*a]*j+[R]*(L-j)
    else:
        a=F(2)
        while K*a*a>=R:a=(a+1)/2
        vs=[-1/(2*gamma*(beta+gamma)*a)]*h+[1/gamma]+[-a/beta]*j+[a*M/beta]*(L-j)
    assert max(map(abs,vs))<=R*min(map(abs,vs))
    # Shrink away all clipping. Scaling is allowed by the model.
    scale=F(1,2)/(gamma*max(map(abs,vs)))
    return tuple(x*scale for x in vs),value,mode,j

def grid_profile(vs,beta):
    """Direct homogeneous minimizer and strict test via integer arithmetic.
    Returns the histogram of V for each k, no sign-order envelope used.
    """
    n=len(vs);m=lcm(*(v.denominator for v in vs))
    vals=tuple(int(x*m) for x in vs)
    b=beta.numerator;d=beta.denominator;g=b+2*d
    cap=tuple(g*x if x>0 else -b*x for x in vals)
    assert max(cap)<d*m
    profiles={}
    for k in range(2,n):
        hist=[0]*(n-k+1)
        for C in combinations(range(n),k):
            selected=[vals[i] for i in C]
            P=max(selected)
            if P<=0:hist[0]+=1; continue
            lo=min(selected)
            # Positive-only extremum is halfway between extreme residuals.
            # In a mixed sample, intersection is P^2/[2(P+|min|)].
            top,bot=(d*(P+lo),2) if lo>0 else (d*P*P,2*(P-lo))
            rank2=sum(t>0 for t in selected)==1
            roof=sorted(cap[i] for i in C)[int(rank2)]
            count=sum(roof>s and top>s*bot for i,s in enumerate(cap) if i not in C)
            hist[count]+=1
        profiles[k]=hist
    return profiles

def witnesses(limit=8):
    count=0
    modes={}
    for a in (F(3,2),F(2),F(3),F(5),F(9)):
        prm=params(a);beta,gamma,rho,M,K=prm
        cases={max(F(1),x+eps) for x in (beta,rho,M,K) for eps in (F(-1,10000),F(0),F(1,10000))}
        for n in range(3,limit+1):
            for k in range(2,n):
                for h in range(1,n-k+1):
                    for R in sorted(cases):
                        vs,value,mode,j=build(n,k,h,prm,R)
                        hist=grid_profile(vs,beta)[k]
                        assert sum(hist[h:])==value,(prm,n,k,h,R,mode,j,hist,value)
                        modes[mode]=modes.get(mode,0)+1
                        count+=1
    print('Rational regimes, constructive exact counts:',count,modes)

def finite_grid():
    configs=tests=0
    for a in (F(3,2),F(2),F(3),F(5),F(9)):
        beta,gamma,rho,M,K=params(a)
        numbers=[F(1),F(11,10),F(3),F(12),F(300)]
        values=[s*x/(1000*gamma) for s in (-1,1) for x in numbers]
        for n in range(3,7):
            for vs in combinations_with_replacement(values,n):
                R=max(map(abs,vs))/min(map(abs,vs))
                for k,hist in grid_profile(vs,beta).items():
                    for h in range(1,n-k+1):
                        v,mode,j=formula(n,k,h,beta,rho,M,K,R)
                        assert sum(hist[h:])<=v,(vs,beta,k,h,v,hist)
                        tests+=1
                configs+=1
    print('Finite grids, signed multisets / (n,k,h,word) checks:',configs,tests)

def case24(Exact):
    # Rational residuals, c=1/100 exactly. Verify without evaluating sqrt(101).
    # Test R below and above the upper breakpoint, which is ~1616.00999994.
    for m,v in [('one',[-1]*8+[1]*16),
                ('middle',[-1]*8+[-F(101,100)]+[-F(102,100)]*9+[F(11,10)]*6),
                ('near',[-1]*8+[F(4021,1000)]+[-1617]*9+[1617]*6),
                ('top',[-1]*8+[F(4022,1000)]+[-1617]*9+[1617]*6)]:
        theta=[F(x)/5000 for x in v]
        law=Exact([x*x for x in theta],theta,[1]*24,F(1,100))
        tally=sum(law.classify(C)[0][8]>=8 for C in combinations(range(24),4))
        assert tally==dict(one=1820,middle=3338,near=3338,top=3422)[m],(m,tally)
        print('24/4/8 c=.01',m,'actual R=',max(map(abs,theta))/min(map(abs,theta)),'count=',tally)
    for d in (0,1):
        row=[(comb(16,4)+8*comb(j,2)*(15-j)-comb(j+d,4),j) for j in range(2,16)]
        assert sorted(row)[-1][1]==9 and sorted(row)[-1][0]>sorted(row)[-2][0]
        print('branch',d,'best, runner-up',sorted(row)[-1],sorted(row)[-2])

if __name__=='__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'math_check'))
    from exact_arbiter import Exact
    case24(Exact);witnesses();finite_grid()
