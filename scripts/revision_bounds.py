"""Sharp conditional intervals and hindsight query counts, empirical rates per second."""
import numpy as np,pandas as pd,ctypes as ct
from pathlib import Path
from scipy.optimize import linprog
from scipy.sparse import diags
from numpy.ctypeslib import ndpointer
out=Path('results/revision')
def oracle(y,a,U,d,target):
    lib=ct.CDLL('./data/oracle.so');fn=lib.oracle
    fn.argtypes=[ct.c_int,ct.c_double,ct.c_double,ct.c_double]+[ndpointer(float,flags='C_CONTIGUOUS')]*3
    fr=np.zeros(len(y)+1)
    k=fn(len(y),U,d,target,np.ascontiguousarray(y),np.ascontiguousarray(a),fr)
    assert k>=0 and fr[k]<target and (k==0 or fr[k-1]>=target-1e-8)
    return k,fr[:k+1]
def interval(y,A,C,Q,U,d):
    n=len(y);bounds=np.tile([0.,U],(n,1)); bounds[Q]=y[Q,None]
    if d is None:
        vals=bounds*A[:,None]
        return np.array([vals.min(1).sum(),vals.max(1).sum()])+C
    from scipy.sparse import vstack
    L=diags([1.,-1.],[0,1],shape=(n-1,n))
    def opt(s):
        res=linprog(s*A,A_ub=vstack([L,-L]),b_ub=np.full(2*n-2,d),bounds=bounds,method='highs')
        assert res.success
        return s*res.fun+C
    return np.array([opt(1),opt(-1)])
def main():
    stats=pd.read_csv(out/'range.csv').set_index('gas')
    rows=[]
    for path in sorted(Path('data').glob('6C*.npz')):
        a=np.load(path);y,b,f,dt=[a[z] for z in ['y','b','f','dt']]
        h=path.stem[:7];gas=path.stem[7:]; n=len(y)
        A=2*(f-b);C=(b*b-f*f).sum();total=A@y+C;coef=-np.sign(total)*A
        step=round(5/float(dt));Q=np.array([i+np.argmax(abs(A[i:i+step])) for i in range(0,n,step)])
        emp=stats.loc[gas,'maximum']; d=stats.loc[gas,'rate_per_s']*dt
        for name,U,rate in [('wide',100,None),('observed',emp,None),('rate',emp,d)]:
            lo,hi=interval(y,A,C,Q,U,rate)/n
            assert lo-1e-8<=total/n<=hi+1e-8
            if rate is None:
                z=np.maximum(coef*(U-y),-coef*y)
                residual=z.sum()-np.r_[0.,np.cumsum(np.sort(z)[::-1])]
                k=np.where(residual<abs(total)-1e-8)[0][0]
            else:
                k,residual=oracle(y,coef,U,d,abs(total))
            rows.append([h,gas,name,n,len(Q),total/n,lo,hi,hi-lo,k,k/n,residual[k-1] if k else None,residual[k],abs(total)])
    df=pd.DataFrame(rows,columns='heat gas envelope n queried D lower upper width k fraction regret_prev regret_k threshold'.split())
    assert len(df)==36
    df.to_csv(out/'bounds.csv',index=False)
    print(df.groupby(['gas','envelope']).agg(width=('width','mean'),floor=('fraction','median')))
if __name__=='__main__':main()
