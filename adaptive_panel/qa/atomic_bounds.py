#!/usr/bin/env python3
"""Post-lock stress test: remove monotonicity and permit arbitrary off branches.

For the four illustrative designs, an exact integer witness for each one-branch
rank-two policy suffices: the feasible set at 1/5 is precisely {0,1}^4.
Raising any component only enlarges the breach event for a fixed draw.
"""
from math import comb
from dual_certificate import Request,replay
import json

def audit():
    out={}
    # h, numbers of suffix Ds in the third atom and of leading Ds in the fourth.
    for n,(h,j,d) in {24:(8,9,20),21:(7,8,17),19:(6,8,15),12:(4,5,10)}.items():
        N=comb(n,4)
        words=['P'*n,'D'*(h+1)+'P'*(n-h-1),
               'P'*(h+1)+'D'*j+'P'*(n-h-1-j),'D'*d+'P'*(n-d)]
        trials=[]
        for a,w in enumerate(words):
            r=tuple(2*int(i==a) for i in range(4))
            x=replay(Request(n,4,r,h),w)
            assert 5*x>N and len(w)==n
            trials.append(dict(map=''.join(map(str,r)),word=w,numerator=x))
        assert 5*comb(n-h,4)<=N
        out[n]=dict(h=h,denominator=N,all_binary_upper=comb(n-h,4),
                    atoms=trials,possible=5**4,feasible=2**4)
    return out

if __name__=='__main__':
    if not __debug__: raise RuntimeError("enable assertions")
    print(json.dumps(audit(),indent=2))

