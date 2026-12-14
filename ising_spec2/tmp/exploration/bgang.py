from anghyp import *
from vir8tw import getHV
from functools import lru_cache
import scipy.linalg as sla
@lru_cache(None)
def rows(D):
    g=9*(D/2/np.pi)**1.875
    f=[]
    for p0 in range(7):
        E=np.linalg.eigvalsh(getHV(14,p0,20,g)[0])
        if p0==0:e0=E[0];E=E[1:]
        f.extend(((u-e0)*2*np.pi/D,p0) for u in E[:5])
    return np.array(sorted(f)).T
def matrix(D,x,K,ratio=.1,nuis=2,dx=1.e-5):
    c0=c[:K];d=h[:K]
    x=np.array(x);t=np.sqrt(D*D-x*x)
    M=np.cos(np.outer(x,p[:K]))*np.exp(-np.outer(t,c0))*mult[:K]
    M=M/(1+M.sum(1))[:,None]
    # for log Z/t
    E,i=rows(D)
    u=t*(2*np.pi/D);v=x*(2*np.pi/D)**2
    N=np.cos(np.outer(v,i))*np.exp(-np.outer(u,E))*(1+(i>0).astype(float))
    N=N/(1+N.sum(1))[:,None]*(2*np.pi/D)
    w=np.array([1.,1.5,2.,3.,5.,7.,8.,10.])
    N=N[:,:8]*(w*.001*(D/3.)**3)
    # 3 Taylor terms large c, nuisance small c first-order
    A=np.hstack([M*d,M*d**2*t[:,None]/2,M*d**3*t[:,None]**2/6])
    B=np.hstack([N[:,:nuis],N[:,:nuis]*(u[:,None]*.0006),N[:,:nuis]*(u[:,None]*.0006)**2])
    eps=(abs(N[:,nuis:]).sum(1)+abs(N[:,0])*(u*.0006)**3)
    # arbitrary precision numerical floor
    eps=np.maximum(eps*ratio,np.exp(-5*t)*dx)
    return A,B,eps
def estimate(xmax=1.8,dx=.1,tmin=1.15,dt=.12,tmax=3.6,K=135,nuis=3,tol=1.e-15):
    mats=[];M=np.eye(3*K)
    for D in np.arange(tmin+.02,tmax,dt):
        x=np.arange(0,min(np.sqrt(D*D-tmin*tmin),xmax),dx)
        if len(x)<2:continue
        A,B,s=matrix(D,x,K,ratio=.2,nuis=nuis,dx=tol)
        C=np.column_stack((np.diag(s),B,np.ones(len(x))*s.max()*1.e15))
        # differences remove last column
        C=np.diff(C[:,:-1],axis=0)
        T=np.diff(A,axis=0)
        R=sla.qr(C.T,mode='economic')[1]
        Z=sla.solve_triangular(R.T,T,lower=True)
        mats.append(Z)
    R=sla.qr(np.vstack([M]+mats),mode='economic')[1]
    inv=sla.solve_triangular(R,M)
    print('tol',tol,'n',nuis,'noise band',np.round(np.log10(np.linalg.norm(inv[:38],axis=1)),1),flush=True)
    return inv
if __name__=='__main__':
 for n in range(1,6):
    for t in [1.e-16,1.e-23]:
        estimate(nuis=n,tol=t)
