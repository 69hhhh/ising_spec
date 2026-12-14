import ad4_geometry as a
from ad4_geometry import *
import numpy as np
import cvxpy as cp
def gap(code):
 return [2000,2000,2000,3000,2000,2000,2000]
a.gaps=gap
def calc(pk,mode):
 V,C,R=search_data(0,pk)
 x=cp.Variable(12);X=cp.reshape(x[:6],(3,2),order='C')
 L=cp.SOC(2-R@x[6:],C@X,axis=1)
 M=cp.SOC(x[6:],np.array(dr)[:,0,:6:2]@X,axis=1)
 U=np.array(list(base(pk,mode)),float)@x<=0
 goal=cp.Parameter(12)
 p=cp.Problem(cp.Maximize(goal@x),[L,M,U])
 def go(h,u=.03):
    T=np.array([1,h,-1])*np.pi/30
    if mode=='S':T-=T[:2].mean()
    v=np.column_stack([np.cos(T),np.sin(T)])
    v[1]*=np.cosh(u)
    goal.value=np.r_[v.ravel(),np.zeros(6)]
    p.solve(solver='CLARABEL',tol_gap_abs=1.e-10,tol_gap_rel=1.e-10,tol_feas=1.e-10)
    return p.value,x.value.copy()
 return go
if __name__=='__main__':
 for m in ['full','S']:
    fs=[calc(i,m) for i in range(6)]
    for h in [0.,.5,1.,1.4,1.5,1.7,2.,2.25,2.5,3.,4.,5.,6.,7.,9.,10.,11.,13.,15.,17.,19.,21.,23.,26.,29.]:
        vals=[f(h) for f in fs]
        n=max(range(6),key=lambda i:vals[i][0])
        z,x=vals[n]
        print(m,h,round(z,7),n,x[:6].round(3) if z>=.999999 else '',round(choose(0,n,x)[0],6) if z>=.999999 else '',flush=True)

