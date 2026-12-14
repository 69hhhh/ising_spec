"""Optional floating point cross-check only. Not an input to either certificate."""
from plane import getHV
from tcs import diag
import numpy as np
from scipy.linalg import eigh
for N,p in [(12,0),(16,2),(18,1),(20,0),(20,5),(20,10),(24,0)]:
    H,V=getHV(N,p,N+p,9)
    E,U=eigh(H)
    D,Q,W=diag(N,p,9)
    A=np.abs((U.T@V@U)[0,:3])
    B=np.abs(W[0,:3])
    err=np.max(np.abs(E-D))
    obs=np.max(np.abs(A-B))
    if err>1e-10 or obs>1e-9:raise ArithmeticError((N,p,err,obs))
    print('N,p',N,p,'dimension',len(E),'abs energy error %.3g, first overlaps %.3g'%(err,obs))
