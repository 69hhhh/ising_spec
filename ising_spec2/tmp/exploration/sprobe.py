"""Subthreshold projected plane transition at nonzero momenta. EXPLORATION ONLY."""
from plane import *
import sys
from scipy.sparse.linalg import eigsh
def space(N,p,Q):
  Z=[labels(N,abs(p),i,Q) for i in [0,1]]
  return [(a.astype(int),b.astype(int),d) if p>=0 else (b.astype(int),a.astype(int),d) for a,b,d in Z]
def matrix(L,R,Q):
  X=make(Q)[2]
  a,b,d=L[0];c,e,g=R[1]
  return X[np.ix_(a,c)]*X[np.ix_(b,e)]
def probe(P,Q,N,spins):
 g=9*P**1.875
 def level(n):
  S=space(N,n,Q);V=matrix(S,S,Q)
  a=len(V)
  H=np.diag(np.concatenate([v[2] for v in S]))
  H[:a,a:]=-g*V;H[a:,:a]=-g*V.T
  e,u=eigsh(H,k=3,which='SA',tol=1e-11,v0=np.cos(np.arange(len(H))))
  return (e,u[:a],u[a:],S)
 def calc(L,R):
  return P**.875*(L[1].T@(matrix(L[3],R[3],Q)@R[2])+L[2].T@(matrix(R[3],L[3],Q).T@R[1]))
 vac=level(0);vac0=vac[0][0]
 A=5.334;B=A*1.618034
 for n in spins:
  l=level(n);r=(*l[:3],space(N,-n,Q))
  D=(l[0]-vac0)/P
  f=calc(vac,l)[0,:]
  V=calc(l,r)
  norm=np.sqrt(np.hypot(A,n/P)*np.hypot(B,n/P)/(A*B))
  s=((np.hypot(A,n/P)-np.hypot(B,n/P))**2-4*(n/P)**2)/A**2
  norm0=norm*V[0,1]*np.sign(f[0]*f[1])
  print(P,N,n,len(l[1])+len(l[2]),np.round(D,3),np.round(f,4),round(s,4),round(norm0,7),flush=True)
if __name__=='__main__':
 Q=int(sys.argv[1]);P=float(sys.argv[2]);n=int(sys.argv[3]);m=int(sys.argv[4])
 for N in range(Q-m-6,Q-m+1,2):probe(P,Q,N,range(n,m+1))

