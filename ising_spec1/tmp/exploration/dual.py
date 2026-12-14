import numpy as np
from scipy.optimize import linprog
from subthreshold import G
def dual(d1=5.334,d2=8.63,ngrid=120,both=True):
 t=np.arange(2,ngrid+1)/40
 w1=1.36e-12
 Eh=np.arange(10.54,80,.04);E=np.r_[np.arange(9.11,11,.01),np.arange(11,16,.03),np.arange(16,60,.3),np.arange(60,300,2)]
 fi=lambda e: np.exp(-np.outer(e,t))
 P=np.r_[np.arange(5.326,5.337,.0002),np.arange(8.583,8.638,.001)]
 N=len(t)
 co=np.r_[np.ones(2*N)*w1, .001082,.023,.00463]
 A=[];b=[]
 def add(matrix,idx=None,y=0):
  M=np.column_stack([matrix,-matrix,np.zeros((len(matrix),3))])
  if idx:M[:,idx]=-1.
  A.append(M);b.append(np.broadcast_to(y,(len(M),)))
 def vals(e):
  return np.exp(-np.outer(e,np.array(list(G))/40))@np.array(list(G.values()),float)
 add(-fi(P));add(-fi(E),None,(.36+E/9)*vals(E)**2*(-1))
 add(Eh[:,None]*fi(Eh),-3)
 add(fi([d1]),-2);add(fi([d2]),-1)
 sc=np.r_[np.ones(2*N)*1e2,1,1,1]
 A=np.vstack(A)
 res=linprog(co*sc*1e5,A*sc,np.concatenate(b),bounds=[(0,None)]*(2*N+1)+[(None,None)]*2, method='highs-ipm')
 print(res.success,res.message,flush=True)
 if res.success:
  z=res.x*sc
  print(res.fun/1e5,z[-3:],sum(z[:-3]),np.sqrt(res.fun/1e5)*.15)
if __name__=='__main__':dual()

