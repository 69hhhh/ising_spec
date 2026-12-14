import numpy as np
from functools import lru_cache
from math import comb,sqrt,pi,prod
from scipy.linalg import eigh
@lru_cache(None)
def basis(a,E,b=1):
    if E==0:return [()]
    return [(i,)+tail for i in range(b+(a-b)%2,E+1,2) for tail in basis(a,E-i,i+2)]
@lru_cache(None)
def coeff(s):
    return prod(comb(2*(i//2),i//2)/4**(i//2)/sqrt(2) for i in s)*prod((j-i)/(j+i) for i in s for j in s if j>i)
@lru_cache(None)
def el(s,t):
    return coeff(s)*coeff(t)*prod((i+j)/(i-j) for i in s for j in t)
def cmat(A,B):
    return np.array([[el(s,t) for t in B] for s in A]).reshape(len(A),len(B))
def states(N,p,a):
    return [(l+r+a/8,(i,j)) for k in range(0,N+1-p,1+a) for l,r in [(k/2+p,k/2)] for i in basis(1-a,k+2*p) for j in basis(1-a,k)]
def matrix(N,p):
    s,t=[states(N,p,a) for a in (0,1)]
    u,v=[x for _,x in s],[x for _,x in t]
    M=cmat([i for i,j in u],[i for i,j in v])*cmat([j for i,j in u],[j for i,j in v])
    return np.array([i for i,x in s+t]),M
def diag(N,p,g):
    d,M=matrix(N,p)
    a,b=M.shape
    V=np.zeros((len(d),)*2)
    V[:a,a:]=M
    V[a:,:a]=M.T
    E,Q=eigh(np.diag(d)-g*V)
    return E,Q,Q.T@V@Q
if __name__=='__main__':
 for g in [5,6,7]:
    for N in [8,12,16,20,24]:
        E,Q,V=diag(N,0,g)
        print(g,N,len(E),round(E[0],6),(E-E[0])[1:6].round(6),np.abs(V[0,:6]).round(6), 'tail', np.linalg.norm(V[0,3:]))
