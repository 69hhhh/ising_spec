import numpy as np
from scipy.optimize import linprog
def best(mode,penalty,tail0=10.54,dt=.035,T=2.,off=.05,diag=False):
 t=off+dt*np.arange(1+int((T-off)/dt))
 n=len(t)
 def g(m):
  X=np.exp(-np.outer(np.atleast_1d(m),t))
  return np.c_[X,-X,np.zeros(len(X))]
 def wt(m):return np.sqrt(m*(.09+m/9))
 z=np.r_[np.arange(tail0,24,.025),np.arange(24,60,.25),np.arange(60,200,2),np.arange(200,500,10)]
 G=g(z)*wt(z)[:,None]
 L=np.r_[G,-G]; L[:,-1]=-1
 if mode==0:q=[5.336,8.633];y=[1,0]
 elif mode==1:q=[5.336,8.633];y=[0,1]
 elif mode==2:q=[5.336];y=[1]
 if diag:
  xx=g(np.r_[q[0]-.014,q[0]+.014,q[1]-.017,q[1]+.017])
  L=np.r_[L,xx,-xx]
  d=np.r_[np.zeros(2*len(z)), np.repeat(y,2)+[.004,.004,.02,.02],-np.repeat(y,2)+[.004,.004,.02,.02]]
 else:d=np.zeros(len(L))
 C=linprog(np.r_[np.ones(2*n)*penalty,1],A_ub=L,b_ub=d,A_eq=g(q),b_eq=y,bounds=(0,None),options={'primal_feasibility_tolerance':1e-9})
 if C.success:
  w=C.x[:n]-C.x[n:2*n]
  return C.x[-1],sum(abs(w)),np.c_[t,w][abs(w)>1e-8], np.exp(-np.outer([5.322,5.3485,8.6175,8.649,10.54],t))@w
if __name__=='__main__':
 for m in range(2):
  for j in range(1,10):
   q=best(m,10.**(-j))
   if q:print(m,j,np.round(q[:2],6),q[3].round(5),q[2].round(3).T if j in [2,5,7] else '')

