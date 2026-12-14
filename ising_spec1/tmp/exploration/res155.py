from isolate_cylinder import *
import sys
P=float(sys.argv[1]);N=int(sys.argv[2])
g=9*P**1.875
C=11.045*P**2*.07**(-1/15)
H,V=getHV(N,0,N,g)
e,U=eigh(H,driver='evd')
v=U.T@(V@U[:,:3]);v[:3]-=1.30*P**.125*np.eye(3)
print('ritz',g,C,e[:5],v[:3], 'Vmax',np.linalg.norm(V[:1000,:],ord=2),flush=True)
for i in range(3):
 c=round(e[i]+C+.015,2)
 S=g*g*block_diag(*[gram(N,0,a,N,c) for a in [0,1]])+.00055*np.eye(len(e))
 R=U.T@S@U
 D=e-e[i];D[i]=1;X=1/D;X[i]=0
 n=len(e)
 def maxeig(M):
  return eigh((M+M.T)/2,eigvals_only=True,subset_by_index=[n-1,n-1])[0]
 # use Frobenius or Schur bound approximating 
 print('R[:3]',R[:3,:3])
 m=np.sqrt(maxeig((R*X).T*X))
 k=maxeig((R*np.sqrt(abs(X))).T*np.sqrt(abs(X)))
 print('i',i,'c',c,'Sii,k,m,Rm',R[i,i],k,m,maxeig(R),'norm V',np.linalg.norm(v[3:,i]),flush=True)
 for j in range(3):
  if j==i:continue
  L=v[:,j]*X
  gn=np.linalg.norm(L)
  L[j]+=1/g
  lin=np.sqrt(L@R@L)
  print('j,gn,lin,S-cross',j,gn,lin,L@R[:,i],flush=True)
 print('lower via schur',eigh(H-S,eigvals_only=True,subset_by_index=[i,i])[0],flush=True)
