import numpy as np
from scipy.optimize import linprog
def build(dt=.02,t0=.05,T=2.1,M=8.94,eps=3.81e-12,weight=.00109,step=.025):
 times=np.arange(t0,T+.0001,dt);n=len(times)
 a=5.33
 z=np.r_[np.arange(10.54,24,step),np.arange(24,48,step*2),np.arange(48,100,step*6),np.arange(100,240,step*20),np.arange(240,700,step*80)]
 e=np.r_[np.arange(M+.0001,10.54,step),z]
 scale=1.e-6
 def row(y):
  return np.exp(-np.outer(y,times))/scale
 mat=np.vstack((row(a),row(a)*times,row(M),row(8.65)*.052**2))
 D=np.vstack((row(e),-row(z)*z[:,None]))
 coef=np.r_[np.zeros(len(e)),-np.ones(len(z))]
 d=np.column_stack((D,-D,coef))
 C=np.r_[np.ones(2*n)*eps/scale,weight]
 r=linprog(C,A_ub=d,b_ub=np.zeros(len(D)),A_eq=np.column_stack((mat,-mat,np.zeros(4))),b_eq=[0,0,0,1],bounds=(0,None),options={'primal_feasibility_tolerance':1e-8})
 if not r.success:print(r.message);return
 p=(r.x[:n]-r.x[n:-1])*eps/scale
 print(dt,t0,'loss',r.fun,'tail',weight*r.x[-1],'eps',sum(abs(p)),flush=True)
 if step<.005: print(p.tolist())
 return p,times
if __name__=='__main__':
 for dt in [.025,.035,.04,.045,.05,.06]:
  for t in [.035,.05,.068]:build(dt,t)
