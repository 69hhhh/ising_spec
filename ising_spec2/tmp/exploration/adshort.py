import numpy as np
from scipy.optimize import minimize
b,c,d=1.9999,2.618,2.753;B=(1+5**.5)/2;D=2*B*np.cos(7*np.pi/30)
a=(b+c-d)/2;B1=b-a;C=c-a
T=1.16
def tri(m):
 e=(m*m+1-D*D)/2/m;f=m-e;k=(1-e**2)**.5
 l=np.array([e-m/2,k]);q=l-np.array([(b-c)/2,0]);n=q/np.linalg.norm(q)
 return l,n
def bound(m,t,op=False,off=0):
 l,n=tri(m);l=l-n*off
 def goal(x):
    u,v,w=x;z=u+v
    h=l-np.array([(u-v)/2,w]);r=(m-z)/2
    return (np.linalg.norm(h+t*r*n) if t else np.linalg.norm(h)+r)-a
 cst=lambda x:[B1*B1-x[0]*x[0]-x[2]*x[2],C*C-x[1]*x[1]-x[2]*x[2],m-x[0]-x[1]]
 x=minimize(goal,[.2,1.2,.9],tol=1e-12,constraints={'type':'ineq','fun':cst})
 if op: print(round(m,4),t,round(x.fun,5),x.x.round(4),np.round(cst(x.x),5))
 return -x.fun,x.x
if __name__=='__main__':
 for m in np.arange(1.9,3.21,.05):
    bound(m,0,True);bound(m,T,True)
