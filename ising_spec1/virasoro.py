"""Chiral irreducible modules and the spin primary, rational arithmetic."""
import os, sys
sys.path.insert(0,os.path.join(os.path.dirname(__file__),'_deps'))
from flint import fmpq as Q, fmpq_mat as Mat
from functools import lru_cache
from math import isqrt
import numpy as np
b=Q(1,16)
def need(x):
    if not x: raise ArithmeticError('verification failure')
def sub(A,r,c):
    return Mat(len(r),len(c),[A[i,j] for i in r for j in c])
def ortho(A):
    n=A.ncols()
    if n<2:
        return Mat([[1]]) if n else A,A
    k=n//2
    r=range(k);s=range(k,n)
    B=sub(A,r,r);C=sub(A,r,s);D=sub(A,s,s)
    X=B.solve(C)
    U,J=ortho(B); V,K=ortho(D-C.transpose()*X)
    W=-(X*V)
    return Mat([list(u)+list(w) for u,w in zip(U.tolist(),W.tolist())]+[[0]*k+list(v) for v in V.tolist()]),Mat([list(j)+[0]*(n-k) for j in J.tolist()]+[[0]*k+list(t) for t in K.tolist()])
class Module:
    def __init__(self,h,N):
        self.h=h
        self.g=[Mat([[1]])]
        self.ids=[[]]
        self.up={}
        self.dn={}
        self.ort=[Mat([[1]])]
        self.wt=[[Q(1)]]
        for k in range(1,N+1):
            G=Mat(0,0)
            I=[(i,j) for i in (1,2) if i<=k for j in range(self.n(k-i))]
            maps={}
            for i in range(1,min(2,k)+1):
                for j in range(1,min(2,k)+1):
                    X=Mat(self.n(k-i),self.n(k-j))
                    if k>=i+j:X+=self.up[k-i,j]*self.dn[k-j,i]
                    if i>j:X+=self.dn[k-j,i-j]*(i+j)
                    if i<j:X+=self.up[k-i,j-i]*(i+j)
                    if i==j:
                        for r in range(self.n(k-i)):X[r,r]+=2*i*(self.h+k-i)+Q(i**3-i,24)
                    maps[i,j]=self.g[k-i]*X
            G=Mat(len(I),len(I),[maps[i,j][a,c] for i,a in I for j,c in I])
            F,r=G.rref()
            J=[next(j for j in range(len(I)) if F[i,j]) for i in range(r)]
            self.ids.append([I[t] for t in J])
            self.g.append(sub(G,J,J))
            for i in range(1,min(2,k)+1):
                rows=[j for j,x in enumerate(I) if x[0]==i]
                self.dn[k,i]=self.g[k-i].solve(sub(G,rows,J)) if rows else Mat(0,r)
                self.up[k,i]=sub(F,range(r),rows)
            U,W=ortho(self.g[k])
            need(U.transpose()*self.g[k]*U==W)
            self.ort.append(U)
            self.wt.append([W[i,i] for i in range(r)])
            need(all(w>0 for w in self.wt[-1]))
    def n(self,k):return self.g[k].ncols()
def blocks(A,B):
    @lru_cache(None)
    def M(i,j):
        if i==j==0:return Mat([[1]])
        if not i:
            return Mat(1,B.n(j),[(B.h+j-r-A.h+r*b)*M(0,j-r)[0,t] for r,t in B.ids[j]])
        L={}
        for r in range(1,min(i,2)+1):
            W=M(i-r,j)*(A.h+i-r-B.h-j+r*b)
            if j>=r:W+=M(i-r,j-r)*B.dn[j,r]
            L[r]=W
        return Mat(A.n(i),B.n(j),[L[r][t,k] for r,t in A.ids[i] for k in range(B.n(j))])
    return M
# Fixed-point conversion. Floor at scale 2**53 followed by a single binary64 conversion.
def rootval(x):
    p=int(x.p);q=int(x.q)
    z=isqrt((p<<106)//q)
    need(z<2**54)
    return float(z)*2.**-53
@lru_cache(None)
def make(N):
    R=Module(b,N//2)
    ns=[None]*(N+1);r=[None]*(N+1)
    d=0
    for i in range(N//2+1):
        r[2*i]=list(range(d,d+R.n(i)));d+=R.n(i)
    rows=[]
    for a in [0,1]:
        A=Module(Q(a,2),(N-a)//2)
        M=blocks(A,R)
        for i in range(len(A.g)):
            ns[i*2+a]=list(range(len(rows),len(rows)+A.n(i)))
            D=[[] for j in range(A.n(i))]
            for j in range(len(R.g)):
                X=A.ort[i].transpose()*M(i,j)*R.ort[j]
                for k,t in enumerate(A.wt[i]):
                    for l,u in enumerate(R.wt[j]):
                        x=X[k,l]
                        D[k].append((-1 if x<0 else 1)*rootval(x*x/(t*u*(1+a))))
            rows.extend(D)
    return ns,r,np.array(rows)
if __name__=='__main__':
    for N in [12,24,36]:
        ns,r,C=make(N)
        print(N,C.shape,np.max(abs(C)),ns[-1][0])

