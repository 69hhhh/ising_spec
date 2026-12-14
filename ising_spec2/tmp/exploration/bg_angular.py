import numpy as np
import scipy.linalg as sla
import bgang as a
from functools import lru_cache
def build(K=480,tmin=1.45,tmax=4.3,dt=.066,xmax=2.6,dx=.073,nuis=6,tol=1.e-16):
    M0=[];ns=[];ts=[];ds=[];tsm=[]
    for D in np.arange(tmin+.04,tmax,dt):
        x=np.arange(0,min(np.sqrt(D*D-tmin*tmin),xmax),dx)
        if len(x)<3:continue
        t=np.sqrt(D**2-x**2)
        E,i=a.rows(D)
        u=t*(2*np.pi/D);v=x*(2*np.pi/D)**2
        N=np.cos(np.outer(v,i))*np.exp(-np.outer(u,E))*(1+(i>0).astype(float))
        N=N/(1+N.sum(1))[:,None]*(2*np.pi/D)
        w=np.array([1.,1.5,2.,3.,5.,7.,8.,10.,11.,13.,15.,17.])
        N=N[:,:len(w)]*(w*.001*(D/3.)**3)
        c=u[:,None]*.0004*(D/3.)**3
        W=np.hstack([N[:,:nuis],N[:,:nuis]*c/2,N[:,:nuis]*c**2/6])
        s=np.maximum(abs(N[:,nuis:]).sum(1)+abs(N[:,0])*c[:,0]**3/20,np.exp(-10*t)*tol)
        M0.append((t,x));ns.append(np.column_stack((W,np.diag(s))))
    R=sla.block_diag(*ns)
    t,x=np.hstack(M0)
    q=np.array([len(e[0]) for e in M0])
    def base(t,x):
        S=np.exp(-np.outer(t,a.c[:K]))*np.cos(np.outer(x,a.p[:K]))*a.mult[:K]
        S/=1+S.sum(1)[:,None]
        d=(a.u[:K]-a.l[:K])*.5
        d[0:17]*=.02
        d[17:]*=1
        d=np.minimum(d,.024)
        v=t[:,None]*d
        return np.hstack((S*d,S*d*v/2,S*d*v*v/6))
    A=base(t,x)
    T=np.delete(np.diff(np.eye(len(x)),axis=0),np.cumsum(q)[:-1]-1,axis=0)
    # angular matrix normalized
    B=T@R;F=T@A
    C=sla.qr(B.T,mode='economic')[1].T
    L=sla.solve_triangular(C,F,lower=True)
    # whiten the fitted coefficients by QR on L.T
    U=sla.qr(np.vstack([L,np.eye(A.shape[1])]),mode='economic')[1]
    H=sla.solve_triangular(U,np.eye(A.shape[1]))
    return H,L@H,base,L,T,C,B
def error(tag,S):
    H,D,base,L,T,C,B=S
    z=np.load(f'tmp/exploration/bgh2{tag}.npz');t=z['t'];x=z['x'];wt=z['w']
    v=(wt*t*np.exp(9*t))@base(t,x)
    f=v@H;g=f@D.T
    sol=sla.solve_triangular(C.T,g)
    print('v',np.linalg.norm(v,1),'first est',np.linalg.norm(f),np.linalg.norm(f,1),'errors',np.linalg.norm(g),np.linalg.norm(sol@B,1),'cond',np.linalg.norm(sol,1),flush=True)
    print('sanity check',np.linalg.norm(v-g@L,1),'ora',np.linalg.norm(f@H.T,1))
if __name__=='__main__':
    S=build()
    for i in range(8):error(i,S)

