from charge_act import *
import numpy as np,mpmath as mp,time
from scipy.linalg import eigh
def decomp(n):
    mp.mp.dps=76
    def m(M):return mp.matrix(M.tolist())
    def a(M):return np.asarray(M.tolist(),dtype=float)
    g,h=matrices(n);Q,T=charge(n)
    b=mp.cholesky(m(g))**-1
    H=m(h)*((11.00112+1/24)*8/15)
    return [a(b*u*b.T) for u in [H,m(Q),m(T)]],b.T
def trial(n):
    t=time.time()
    (h,q,u),B=decomp(n)
    print('degree',n,'time',time.time()-t,flush=True)
    for i,mid in enumerate([.724785,-.01543]):
        low=[5.32729,8.385][i]**2
        high=[8.385,8.78][i]**2
        for fac in [1,100,1e4,1e6,1e8,1e10,1e12]:
            mu=mid
            for iteration in range(8):
                w,v=eigh(h+fac*(u-2*mu*q),subset_by_index=[0,0])
                x=v[:,0]
                mu=x@q@x
            var=x@u@x-mu**2
            E=x@h@x
            err=np.sqrt(max(var,1e-18)*((high-low)/max(high-E,1e-10)))
            y=np.array((B*mp.matrix(x.tolist())).tolist(),dtype=float).reshape(-1)
            print(i,fac,'m',np.sqrt(E),'mu',mu,'res',np.sqrt(max(0,var)),'bound',err,flush=True)
if __name__=='__main__':
    for n in [14,16,18,20,22]:trial(n)

