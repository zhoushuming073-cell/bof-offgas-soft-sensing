"""Independent bounded-range grid with saturated optima/caps.
Compare the exact right derivative of the max regret at each omitted cap
against zero. No project/review implementation is imported. Integer math.
"""
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as F
from math import comb
from json import dumps

def upper(n,k,h,beta,rho,M,R):
    T,L=comb(n-h,k),n-h-1
    if R<=beta: return 0
    if R <= (rho if k==2 else M): return T
    if k==2: return T+h*L
    K=2*(beta+2)*(2*beta+2)*M/beta
    return max(T+h*comb(j,k-2)*(L-j)-comb(j+int(R<=K),k)
               for j in range(k-2,L+1))

def eval_hist(v,q,beta,k,draws):
    """v_j/q is theta_i; compare exact integers in z=q*denominator(beta)*x."""
    b,d=beta.numerator,beta.denominator
    W=q*d
    S=tuple(min(W,(b+2*d)*t if t>0 else -b*t) for t in v)
    p=tuple(vv*d for vv in v)
    z=tuple(min(max(pj,0),W) for pj in p)
    regimes=[]
    for s in set(S):
        if s<W:
            regimes.append((s,tuple(((s-u)**2-(w-u)**2,s-u) for u,w in zip(p,z))))
    lookup=dict(regimes)
    H=[0]*(len(v)-k+1)
    for C,omit in draws:
        a=sum(v[i]<0 for i in C)
        if a==k:
            H[0]+=1
            continue
        cap=sorted(S[i] for i in C)[int(a==k-1)]
        cnt=sum(S[i]<cap and max(lookup[S[i]][j] for j in C)[1]<0 for i in omit)
        H[cnt]+=1
    return H,int(any(x==W for x in S))

def plateau_check():
    check=0
    for n in range(4,35):
        for k in range(3,n):
            for h in range(1,n-k+1):
                L=n-h-1
                v0=max(h*comb(j,k-2)*(L-j)-comb(j,k) for j in range(k-2,L+1))
                v1=max(h*comb(j,k-2)*(L-j)-comb(j+1,k) for j in range(k-2,L+1))
                assert (v0==v1)==(L==k-1 or (k==3 and L==3))
                assert v0>=v1>0
                check+=1
    return check

def tests():
    # beta from rho via beta=rho^2/(2(rho+1)). beta=.25 boundary is rho=1.
    rs=(F(1,10),F(9,10),F(1),F(11,10),F(2),F(1)+F(141421,100000),F(3),F(7))
    vals=(-192,-64,-16,-4,-1,1,4,16,64,192)
    test=0
    panels=0
    with_saturation=0
    saturation_tests=0
    at_one=0
    for rho in rs:
        beta=rho*rho/(2*(rho+1))
        M=max(F(1),rho)
        for n in range(3,7):
            draw_table={k:[(C,tuple(i for i in range(n) if i not in C))
                           for C in combinations(range(n),k)] for k in range(2,n)}
            for v in combinations_with_replacement(vals,n):
                panels+=1
                R=F(max(map(abs,v)),min(map(abs,v)))
                sat_for_panel=False
                for k in range(2,n):
                    H,sat=eval_hist(v,16,beta,k,draw_table[k])
                    sat_for_panel |= bool(sat)
                    for h in range(1,n-k+1):
                        bound=upper(n,k,h,beta,rho,M,R)
                        assert sum(H[h:])<=bound,(n,k,h,beta,v,R,H,bound)
                        test+=1
                        saturation_tests+=sat
                        at_one+=(R==1)
                with_saturation+=int(sat_for_panel)
    # exact c=3 and c=9/16 at the R=1 formula breakpoint; include both sides.
    edge_regimes=0
    for beta,rho in [(F(1,5),F(1,5)+F(1,2)),(F(1,4),F(1)),
                     (F(1,2),F(1)+F(1,2)),(F(1),F(2)+F(1,2)),(F(2),F(5))]:
        # The exact rational approximations to irrational rho here lie on the
        # same side of R=1 as true rho; verify via polynomial at R=1.
        assert (rho<1)==(4*beta<1)
        for n in range(3,9):
            for k in range(2,n):
                draws=[(C,tuple(i for i in range(n) if i not in C)) for C in combinations(range(n),k)]
                for h in range(1,n-k+1):
                    v=(-1,)*(h+int(k==2 and rho<1))+(1,)*(n-h-int(k==2 and rho<1))
                    H,_=eval_hist(v,32,beta,k,draws)
                    assert sum(H[h:])==upper(n,k,h,beta,rho,max(F(1),rho),F(1))
                    edge_regimes+=1
    return [panels,test,with_saturation,saturation_tests,at_one,edge_regimes]

if __name__=='__main__':
    a,b,c,d,e,f=tests()
    print(dumps(dict(ordered_panel_multisets=a,exact_checks=b,
                     panels_with_cap_clipping=c,checks_with_cap_clipping=d,
                     checks_R_1=e,exact_breakpoint_constructive_checks=f,
                     coinciding_plateaus_formula_checks=plateau_check()),indent=2))

