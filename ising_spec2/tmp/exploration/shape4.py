import itertools,numpy as np
from scipy.optimize import differential_evolution
from math import pi,cos,sin
g=pi/30;v=2*cos(pi/5);nn=lambda x:np.linalg.norm(x,axis=-1)
def kk(i,j,a,b,l,h,c,d):
   k=np.array([r*m*np.array([cos(q*g),sin(q*g)]) for r,m,q in [(i,1,a),(j,1,-b),(l,-1,-c),(h,-1,d)]])
   assert nn(k.sum(0))<1.e-8
   return k[0]+k[1:]
def shape(v,k):
   s,t,u=v.reshape(3,2)
   a=np.array([s,t,u])
   c=(nn(np.roll(a,1,0)+np.roll(a,2,0))+nn(np.roll(a,1,0)-np.roll(a,2,0)))/2
   z=nn(a)
   h=max(z+np.minimum(c, np.maximum(np.roll(c,1),np.roll(c,2))))
   P=(s+t+u)/2
   y=np.r_[[P],a-P]
   M=nn(y[:,None]-y[None,:])
   h=max(h,max(np.sum(M[np.ix_(j,j)])/4 for j in itertools.combinations(range(4),3)))
   return -np.sum(a*k)/h
if __name__=='__main__':
 for idx,k in enumerate([kk(1,v,9,5,1,v,9,5),kk(1,1,1,1,1,v,9,5),kk(1,v,5,3,1,v,5,3),kk(1,v,5,3,v,v,7,7)]):
    print('k',idx,k,flush=True)
    res=differential_evolution(shape,[(-1,1)]*6,args=(k,),tol=1.e-6,maxiter=150,popsize=8)
    print(res.fun,res.x,flush=True)
