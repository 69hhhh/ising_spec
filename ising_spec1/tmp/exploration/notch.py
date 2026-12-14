import numpy as np
from scipy.optimize import linprog
def step(a,b,d=.05,k=46,eps=1.36e-12,detail=False):
 A=5.335
 x=lambda E:np.exp(-d*np.asarray(E))
 D=lambda E:x(E)*(x(E)-x(A))**2*(x(E)-x(a))*(x(E)-x(b))
 n=k-4
 v=np.arange(n)
 def row(E):
  q=x(E)
  return q[:,None]**v
 z=np.r_[np.arange(10.54,22,.015),np.arange(22,60,.1),np.arange(60,200,.5),np.arange(200,500,5)]
 Q=np.r_[np.arange(8.33,a,.02),a,b,np.arange(b,10.54,.02),z]
 R=row(Q)
 G=row(z)*(D(z)*z)[:,None]
 den=.052**2
 fac=(1+x(A))**2*(1+x(a))*(1+x(b))
 # nonnegative Q on allowed support; signs d2 force positive Q; scale
 Y=[8.6175,8.6489]
 H=row(Y)*(-D(Y)*den)[:,None]
 M=1e10
 c=np.r_[np.ones(2*n)*fac*eps*M,.001082]
 r=linprog(c,A_ub=np.r_[np.c_[-R,R,np.zeros(len(R))],np.c_[G*M,-G*M,-np.ones(len(G))],np.c_[-H*M,H*M,np.zeros(len(H))]],b_ub=np.r_[np.zeros(len(R)+len(G)),[-1,-1]],options={'primal_feasibility_tolerance':1e-8})
 if r.success:
  print(a,b,d,r.fun,r.x[-1]*.001082,flush=True)
  q=r.x[:n]-r.x[n:2*n]
  if detail:
   print(q);print(np.roots(q[::-1])[:])
  return q
 else: print(r.message)
if __name__=='__main__':
 for a,b in [(8.36,9.28),(8.40,9.13),(8.42,9.07),(8.45,8.995),(8.48,8.92),(8.50,8.89),(8.55,8.79)]:
  for d in [.04,.05,.08]:
   step(a,b,d,int(2.35/d))


