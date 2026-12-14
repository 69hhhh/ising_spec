import numpy as np
from scipy.optimize import linprog
from scipy.interpolate import RectBivariateSpline
p,k,l,u=np.loadtxt("data/vir8_levels.txt").T
# first 115
l=l/1e6;u=u/1e6;c=(l+u)/2;h=(u-l)/2;mult=2.-(p==0)
h=np.minimum(.012,h)
er=np.loadtxt("data/by_twist.txt").reshape(8,16,-1)
est=RectBivariateSpline(.205*np.arange(8),1.03+np.arange(16)*.16,np.log10(.5*(er[:,:,3]-er[:,:,2])/1e30))
def ker(t,x,scale=10,K=130):
    k=np.cos(x[:,None]*p[:K])*np.exp(-np.outer(t,c[:K]-scale))*mult[:K]
    r=1+(k@np.ones(K))*np.exp(-scale*t)
    cost=np.exp(scale*t)*10.**est.ev(x,t)/t
    return (k/r[:,None])*h[:K],cost
def nodes(xm=1.435,dx=.16,t0=1.05,t1=3.44,dt=.13,scale=10,K=130):
    a,x=np.meshgrid(np.arange(t0,t1,dt),np.arange(dx,xm+1e-5,dx))
    a,x=a.ravel(),x.ravel()
    t=np.sqrt(np.maximum(0,a*a-x*x))
    u=t>=1.03;t,x,a=t[u],x[u],a[u]
    j,r=ker(t,x,scale,K)
    l,er=ker(a,x*0,scale,K)
    return j-l*np.exp(scale*(t-a))[:,None],r+er*np.exp(scale*(t-a))
def hypo(eps=.1,K=120,dx=.14,dt=.125):
    f,cost=nodes(K=K,dx=dx,dt=dt)
    A=np.vstack([np.eye(K),f/(eps*cost)[:,None]])
    q,r=np.linalg.qr(A)
    b=np.linalg.inv(r)
    print('method QR',eps,'first',np.round(np.linalg.norm(b,axis=1)[:32],4))
    for i in [0,3,7,8,17,20,28,30,31,33,37,50,71,95]:
        r=linprog(-b[i],np.r_[q,-q],np.ones(len(q)*2))
        print(i,p[i],round(l[i],3),round(-r.fun,7),flush=True)
if __name__=='__main__':
 for e in (1,.1,.001,1e-6):hypo(e)
