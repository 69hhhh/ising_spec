import numpy as np
from scipy.optimize import differential_evolution, minimize
ga=np.pi/30;B=2*np.cos(6*ga);G=2*B*np.cos(ga)
def setup(h=3,x=.3,t=0,mode=0,l=4.99999):
    if mode<0:h=-h;mode=-mode
    M,N,u,v=[(1,1,-6,6),(1,B,-12,6),(B,B,-10,10)][mode]
    th=np.array([h+u,h+v,0])*ga
    mass=np.array([M,N,G]);mv=mass*np.cosh([x-t,x-t,t])
    return mass,np.array([2,2,2*B]),l,mv[:,None]*np.array([np.cos(th),np.sin(th)]).T
def one(r,par,j,ne=40):
    m,g,l,q=par
    rad=np.insert(r[:2],j,1.)
    a=r[2:]
    V=np.exp(1j*a)*rad
    phi=np.arange(ne)*(np.pi/ne);e=np.r_[phi,a,np.angle(V[0]-V[1]),np.angle(V[1]-V[2]),np.angle(V[2]-V[0])]
    u=rad+np.cos(e[:,None]-a)*rad
    def part(U):
        t=U.argmax(1)
        return (g[t]-m[t])*(2*U.max(1)+U.min(1)-U.sum(1))-(m.sum()-l)*U.min(1)
    return .5*max(part(u)+part(2*rad-u))+rad@m-(q[:,0]+1j*q[:,1]).conj()@V.real if False else .5*max(part(u)+part(2*rad-u))+rad@m-((q[:,0]-1j*q[:,1])@V).real
def opt(h,x,t,mode,l=4.9999):
    p=setup(h,x,t,mode,l)
    th=np.angle(p[-1][:,0]+1j*p[-1][:,1])
    sols=[]
    for j in range(3):
        for i in range(4):
            r=minimize(one,np.r_[i//2,i%2,th],args=(p,j),bounds=[(0,1)]*2+[(None,None)]*3,method='SLSQP',options={'ftol':1.e-9})
            sols.append((r.fun,j,r.x))
    v,j,z=min(sols,key=lambda s:s[0]);print(h,x,t,mode,round(v,5),np.round(np.r_[np.insert(z[:2],j,1),z[2:]/ga],2),flush=True)
if __name__=='__main__':
 for h in [0,3,6,9]:
    for mode in [0,1,2]:
        for x in [.01,.27,.49]:opt(h,x,min(.05,x*.2),mode)

