import numpy as np
from scipy.optimize import linprog
z=np.r_[np.arange(10.54,26,.018),np.arange(26,100,.12),np.arange(100,700,1.)]
def calc(b,eps=4e-12):
 a=5.335
 t=np.arange(.01,2.101,.02); n=len(t)
 def row(z):
  x=np.exp(-np.outer(z,t))/eps
  return np.column_stack((x,-x,np.zeros(len(x))))
 C=row(np.r_[np.arange(b,10.54,.01),z])
 h=z[(z<10.62)|((z>=10.88)&(z<10.95))|((z>=11.72)&(z<11.8))|((z>=12.79)&(z<12.96))|(z>=13.90)]; T=row(h)*(-h[:,None]); T[:,-1]=-1
 E=row(a)
 R=linprog(np.r_[np.ones(2*n),.00085],A_ub=np.vstack((C,T)),b_ub=np.zeros(len(C)+len(T)),A_eq=np.vstack((E,E*np.r_[t,t,0],row(8.66)*.052**2)),b_eq=[0,0,1],bounds=(0,None))
 if R.success:print(b,R.fun,[(float(round(t[i],3)),float(round(x,5))) for i,x in enumerate(R.x[:n]-R.x[n:-1]) if abs(x)>1e-7])
 else: print(R.message)
for b in [8.75,8.78,8.80,8.84]:calc(b,2e-12)

