from bdgeo import *
import numpy as np
from scipy.optimize import linprog
I=[tuple(i for i in range(4) if w>>i&1) for w in range(1,15)]
P=np.array([[int(i in J)-int(3 in J) for J in I] for i in range(3)])
rA=abs(np.array(dr)[:,0,:6:2]@P)
def metrics(x,gs,verb=1):
    X=np.array(x[:6]).reshape(3,2)
    dis=np.linalg.norm(np.array(dr)[:,0,:6:2]@X,axis=1)
    wt=np.array([g.weight(gs,L) for L in I])/1000
    best=0
    for l in np.arange(180)*np.pi/180:
        v=X@np.array([np.cos(l),np.sin(l)])
        d=linprog(-wt,A_ub=rA.astype(float),b_ub=dis,A_eq=P,b_eq=v)
        if -d.fun>best:
            best=-d.fun;e=l;opt=d.x
    print(best,e*180/np.pi,{I[j]:round(z,5) for j,z in enumerate(opt) if z>1.e-7})
    print('distance surplus',dis-rA@opt,'target',float(np.array(target(0)[:6])@X.ravel()))
    g.gaps=lambda _:gs
    print('original',g.choose(0,0,np.r_[X.ravel(),dis]))
A1=[.2492,.1541,.2287,.0703,.0488,.2449]
A2=[.2094,.1641,.2647,.0556,.0654,.2108]
G1=[2000,2999,2000,2618,2999,2999,2999]
G2=[2999,2618,2000,2618,2999,2999,2999]
if __name__=='__main__':
    metrics(A1,G1)
    metrics(A2,G2)

