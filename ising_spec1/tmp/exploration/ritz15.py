from isolate_cylinder import *
import sys
from scipy.linalg import solve
P=1.55;N=30
g=9*P**1.875
C=11.045*P**2*.07**(-1/15)
H,V=getHV(N,0,N,g)
e,U=eigh(H,driver='evd')
v=U.T@(V@U[:,:3]);v[:3]-=1.30*P**.125*np.eye(3)
ph=np.sign(v[0,1]*v[0,2])
print('ritz',g,C,e[:5],v[:3],flush=True)
for i in range(3):
 hi=[5.24,13.54,18.68][i]
 d=[.041,.076,.23][i]
 lo=(e[i]-d-C)*.93/1.07
 def dop(r,c,d0):
  S=g*g*r*block_diag(*[gram(N,0,a,N,c) for a in [0,1]])+(.00055 if r==1 else -.00055)*np.eye(len(e))
  R=U.T@S@U
  D=e-e[i]+d0;D[i]=1;X=1/D;X[i]=0
  v1=v*X[:,None];v1[:3]+=np.eye(3)/g
  v1[:,i]=0;v1[i,i]=1
  # low cyclic subspace, solve for complete
  T=R@v1
  I=np.arange(len(e))!=i
  H0=np.diag(D[I])-R[I][:,I]
  corr=solve(H0,T[I],assume_a='sym')
  W=T.copy();W[I]+=R[I][:,I]@corr;W[i]+=R[i,I]@corr
  print('i',i,'r',r,'δ',np.linalg.norm(corr[:,i]),'lin',v1.T@W,flush=True)
  tmp=np.linalg.norm((R*X).T*X)
  print('frobenius m',tmp**.5,'delta',W[i,i],'ll',np.linalg.norm(X*W[:,i]),flush=True)
  return W,v1.T@W,X,R
 W,A,X,R=dop(1,hi,0)
 W1,B,X1,R1=dop(.93/1.07,lo,d)
 for j in range(3):
  if j==i:continue
  L=(X-X1)*v[:,j]
  print('i,j',i,j,'lin est',(A[i,j]+B[i,j])/2,'error',np.sqrt((A[i,i]-B[i,i])*(A[j,j]-B[j,j]))/2,'rem',np.sqrt(A[i,i]*(L@R@L)/.56),flush=True)
