import numpy as np
from scipy.optimize import linprog
from subthreshold import G
def solve(start=10.42,lim=9.11,dp=.05,D=3.6,cost=1.8e-17,terms=2,dbg=False):
 # r(A)=r'(A)=0, r(8.632)=1
 m=8.632; a=5.332
 T=np.arange(.05,D+.001,dp);N=len(T)
 def basis(E):return np.exp(-np.outer(np.asarray(E)-m,T))
 def g(e):return np.exp(-np.outer(e,np.array(list(G))/40))@np.array(list(G.values()),float)
 def w(e,P):return np.sqrt(e*(e/9+.09*P))
 E=np.r_[np.arange(lim,13,.015),np.arange(13,23,.05),np.arange(23,55,.15),np.arange(55,110,.5),np.arange(110,420,2),start]
 M=E>=start
 obj=np.r_[np.tile(np.exp(T*m),2)*cost*150*1e4,42.,51.]
 mat=[];rhs=[]
 def add(x,v,k):
  Z=np.column_stack([x,-x,np.zeros((len(x),2))]); Z[:,k]=-1
  mat.extend([Z,np.column_stack([-x,x,Z[:,-2:]])]);rhs.extend([v,-v])
 add(basis(E[M])*w(E[M],1.5)[:,None],g(E[M])*w(E[M],1.5),-2)
 add(basis(E)*w(E,4)[:,None],np.zeros(len(E)),-1)
 eq=np.vstack([basis(a)*(-T)**i for i in range(terms)]+[basis(m)])
 eq=np.c_[eq,-eq,np.zeros((len(eq),2))]
 res=linprog(obj,A_ub=np.vstack(mat),b_ub=np.concatenate(rhs),A_eq=eq,b_eq=[0]*terms+[1],options={'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 if not res.success:print(res.message);return
 r=res.x[:N]-res.x[N:2*N]
 L=sum(abs(r)*np.exp(T*m))
 print('C,terms,obj',start,terms,round(res.fun,5),'L',L,'eff',res.x[-2:],'A',basis(a)@r,'B',basis([8.52,8.583,8.637,8.70])@r,flush=True)
 if dbg:
  print([(round(t,3),v) for t,v in zip(T,r) if v])
 return T,r
if __name__=='__main__':
 for c in [10.42,10.52,10.32]:
  for n in [1,2]:
   solve(c,terms=n,dbg=False)
   solve(c,cost=3.9e-18,terms=n)
