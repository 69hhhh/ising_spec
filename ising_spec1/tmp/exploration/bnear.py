import numpy as np
from scipy.optimize import linprog
def opt(B,C=8.78,dt=.025,T=3,h=.05,d2=8.6221,eps=1.36e-12,wt=.001082,wt2=.00161,detail=False):
 t=np.arange(h,T+.0001,dt); n=len(t)
 def basis(e):return np.exp(-np.outer(e,t))*1.e8
 z=np.r_[np.arange(10.54,14,.012),np.arange(14,25,.03),np.arange(25,60,.15),np.arange(60,170,.6),np.arange(170,500,2.)]
 s=np.r_[np.arange(C,10.54,.007),z]
 b=np.r_[np.arange(8.385,B,.02),B]
 d=np.linspace(d2,8.6425,4)
 a=5.332
 def add(g,extra=(0,0,0)):
  return np.column_stack((g,-g,np.tile(extra,(len(g),1))))
 A=np.vstack((add(-basis(b)),add(basis(d),(0,0,-1)),add(-basis(s)*s[:,None],(-1,0,0)),add(basis(z)*z[:,None],(0,-1,0))))
 E=add(np.stack([(-t)**k*basis(a)[0] for k in range(2)]))
 obj=np.r_[np.full(n*2,eps*1.e8*1.e3),wt2*1.e3,wt*1.e3,4.625]
 r=linprog(obj,A_ub=A,b_ub=np.r_[-np.ones(len(b)),np.zeros(len(A)-len(b))],A_eq=E,b_eq=np.zeros(len(E)),options={'primal_feasibility_tolerance':1e-8})
 if not r.success:print(r.message);return
 v=(r.x[:n]-r.x[n:2*n])*1.e8
 print(B,C,r.fun,'noise',sum(abs(v))*eps*1.e3,'remainders',r.x[-3:]*obj[-3:],flush=True)
 if detail:
  print({round(u,4):round(w,9) for u,w in zip(t,v) if w})
  print(np.array([basis(yy)[0]@v*1.e-8 for yy in [5.327,5.337,8.38,8.55,8.59,8.60,8.6221,8.64,8.78,9.,9.25,9.5,10.,10.54]]))
 return v,t
if __name__=='__main__':
 for b,c in [(8.48,9.2),(8.5,9.1),(8.55,8.97),(8.58,8.88),(8.59,8.85),(8.60,8.82)]:
  opt(b,c,detail=b==8.59)
