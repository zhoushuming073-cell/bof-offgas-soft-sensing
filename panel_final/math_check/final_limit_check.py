from itertools import combinations,product
from math import comb
def b(n,k):return comb(n,k) if 0<=k<=n else 0
def known(n,k,h,r,d):
    N=len(r)
    Z=L=0
    for a,t in enumerate(r):
        if not t:continue
        m=h+t-1
        if d>=m:
            v=b(n-d,k-a)*sum(b(m,u)*b(d-m,a-u) for u in range(t))
        else:
            v=b(d,a)*sum(b(m-d,u)*b(n-m,k-a-u) for u in range(t-a))
        L+=v
        if a<t:Z+=v
    return Z,L
checks=0
for n in range(2,8):
    for k in range(1,min(4,n-1)+1):
        for h in range(1,n-k+1):
            for d in range(n+1):
                # classify rank-wise contributions separately, no formula.
                counts=[[0]*(k+1) for _ in range(k)]
                for C in map(set,combinations(range(n),k)):
                    a=sum(i<d for i in C)
                    if a==k:continue
                    U=[i for i in range(n) if i not in C][h-1]
                    t=sum(i<U for i in C)
                    assert (any(i>U and i>=d for i in C) or t==k)
                    for rank in range(t+1,k+1):counts[a][rank]+=1
                for r in product(range(k+1),repeat=k):
                    Z,L=known(n,k,h,r,d)
                    assert Z==sum(counts[a][t] for a,t in enumerate(r) if a<t)
                    assert L==sum(counts[a][t] for a,t in enumerate(r))
                    assert (L>Z)==any(0<t<=a and h+a<=d<=n-k+a for a,t in enumerate(r))
                    checks+=1
print('known-(d) plateau counts, all maps through n=7,k=4:',checks)
pairs=[known(24,4,8,(1,1,1,2),d) for d in range(25)]
Z,L=map(max,zip(*pairs))
print('24/4/8 (Z,L)',Z,L,'argmax L:',[d for d,(a,c) in enumerate(pairs) if c==L])
assert (Z,L)==(1820,3338)
print('diff:',3422-L)
for h in (1,2,4,8):
    k=min(k for k in range(1,24-h+1) if 5*comb(24-h,k)<=comb(24,k))
    print('k at h',h,k)
