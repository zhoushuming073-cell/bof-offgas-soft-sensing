"""Planning only: independent Gaussian episode differences, unknown SD.
No historical BOF outcomes are used. Units: reference-MSE percentage points.
"""
from math import ceil, log
from scipy.stats import norm, t, nct, binom, chi2
from scipy.optimize import brentq

ALPHA = .05
DELTA = 1.0  # 2 pp alternative minus 1 pp null margin
HEATS = 12  # lower bound per disjoint main-design episode

def power(n, sigma, J=4):
    return float(nct.sf(t.ppf(1-ALPHA/J,n-1),n-1,DELTA*n**.5/sigma))

def minimum(sigma,J=4,target=.8):
    z = ceil(((norm.ppf(1-ALPHA/J)+norm.ppf(target))*sigma/DELTA)**2)
    n = 2
    while power(n,sigma,J)<target:
        n += 1
    assert n==2 or power(n-1,sigma,J)<target
    return z,n,HEATS*n

if __name__=='__main__':
    print('sigma, J1 marginal, J4 marginal, J4 joint conservative, J8 marginal, J16 marginal (normal N, t N, heats)')
    for s in [.25,.5,.75,1,1.5,2,3,5,10]:
        print(s,[minimum(s,j,p) for j,p in [(1,.8),(4,.8),(4,.95),(8,.8),(16,.8)]])
    print('N, marginal powers at sigma=.5,1,2,3,5; max SD for marginal .8 and conservative joint .8; rare event probability; zero-event upper bound; pilot SD upper factor')
    for n in [3,4,5,6,8]:
        print(n,[round(power(n,s),6) for s in [.5,1,2,3,5]], [brentq(lambda s: power(n,s)-p,.01,100) for p in [.8,.95]], 1-.95**n,1-.05**(1/n),((n-1)/chi2.ppf(.05,n-1))**.5)
    print('at least one 5% event',ceil(log(.2)/log(.95)), 'zero-event n',ceil(log(.05)/log(.95)))
    for q in [.25,.5,.75,1.]:
        print('switch probability',q,[(p,next(n for n in range(59,2000) if binom.sf(58,n,q)>=p)) for p in [.8,.95]])
