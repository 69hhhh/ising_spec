from metrics import *
from scipy.optimize import minimize, differential_evolution
import warnings
warnings.filterwarnings('ignore')
def solve(x,gs,n,hint=None,rep=100):
    X=np.array(x[:6]).reshape(3,2)
    R=np.linalg.norm(np.array(dr)[:,0,:6:2]@X,axis=1)
    G=np.array(gs)/1000
    DR=np.array(dr)[:,0,:6:2]
    d=np.arange(n)
    def vals(q):
        p=X@np.array([np.cos(q[0]),np.sin(q[0])])
        u=q[1:n]
        v=q[n:n+3*n-3].reshape(n-1,3)
        v=np.vstack([v,p-v.sum(0)])
        phi=np.r_[0,u,2*np.pi]
        a=q[4*n-3:].reshape(6,n)
        y=phi[:-1]+a*np.diff(phi)
        z=(y[:,:,None]-phi[None,None,:-1])/2
        return v,phi,a,y,z
    def loss(q):
        v=vals(q)[0]
        U=np.c_[v,np.zeros(n)]
        o=np.argsort(-U,axis=1)
        diff=-np.diff(np.sort(U)[:,::-1],axis=1)
        return -sum(G[o[:,0]]*diff[:,0]+G[np.minimum(o[:,0]+o[:,1]-1,5-o[:,0]-o[:,1])+4]*diff[:,1]+G[o[:,3]]*diff[:,2])
    def c(q):
        v,phi,a,y,z=vals(q)
        d=DR@v.T
        val=np.sum(d[:,None,:]/np.tan(z),axis=-1)
        xperp=DR@X@np.array([-np.sin(q[0]),np.cos(q[0])])
        return np.r_[(np.abs(xperp[:,None])-abs(val)).ravel(), np.diff(phi)-0.01,R-np.sum(abs(d),axis=1)]
    from scipy.optimize._numdiff import approx_derivative
    def fast(q):
        v,phi,a,y,z=vals(q)
        d=DR@v.T
        T=np.tan(z);val=np.sum(d[:,None,:]/T,axis=-1)
        per=X@np.array([-np.sin(q[0]),np.cos(q[0])])
        xperp=DR@per
        f1=(np.abs(xperp[:,None])-abs(val)).ravel()
        f=np.r_[f1,np.diff(phi)-0.01]
        v0=np.c_[v,np.zeros(n)]
        o=np.argsort(-v0,axis=1)
        o1=np.minimum(o[:,0]+o[:,1]-1,5-o[:,0]-o[:,1])+4
        c0=np.c_[G[o[:,0]],G[o1]-G[o[:,0]],G[o[:,3]]-G[o1],-G[o[:,3]]]
        c1=np.empty_like(c0);c1[d[:,0].astype(int)[:0]]=0;c1[np.arange(n)[:,None],o]=c0
        cost=-np.sum(v0*c1)
        lgrad=np.zeros_like(q)
        lgrad[0]=-per@c1[-1,:3];lgrad[n:4*n-3]=(c1[-1,:3]-c1[:-1,:3]).ravel()
        gr=np.zeros((6*n+n,len(q)))
        vgr=gr[:6*n].reshape(6,n,-1)
        s=np.sign(val)
        vgr[:,:,0]=-np.sign(xperp[:,None])*(DR@v.sum(0))[:,None]-s*(DR@per)[:,None]/T[:,:,-1]
        vgr[:,:,n:4*n-3]=(-s[:,:,None,None]*DR[:,None,None,:]*(1/T[:,:,:-1]-1/T[:,:,-1:])[:,:,:,None]).reshape(6,n,-1)
        zgr=s[:,:,None]*d[:,None,:]*(1+T**-2)/2
        grad=zgr.sum(-1)
        E=np.eye(n+1)[:,1:n]
        vgr[:,:,1:n]=grad[:,:,None]*(E[None,:-1]+a[:,:,None]*np.diff(E,axis=0)[None,:,:])-zgr[:,:,1:]
        gr[np.arange(6*n),np.arange(4*n-3,len(q))]=(grad*np.diff(phi)).ravel()
        gr[6*n:,1:n]=np.diff(E,axis=0)
        return cost,lgrad,f,gr
    best=0
    np.random.seed(4)
    for r0 in range(rep):
        init=np.r_[np.random.rand()*np.pi,np.arange(1,n)*np.pi*2/n, np.random.randn(3*(n-1))*.05,np.random.rand(6*n)*.5+.25]
        if r0==0 and hint is not None:init=hint
        res=minimize(lambda q:fast(q)[:2],init,method='SLSQP',jac=True,bounds=[(None,None)]*n+[(-.4,.4)]*(3*n-3)+[(1.e-5,.99999)]*(6*n),constraints=[dict(type='ineq',fun=lambda q:fast(q)[2],jac=lambda q:fast(q)[3])],options={'ftol':1.e-9,'maxiter':120})
        if -res.fun>best and c(res.x).min()>-1.e-5:
            best=-res.fun;ans=res.x;v,phi,*_=vals(ans)
            print(r0,best,ans[0],phi.round(3),v.round(4).tolist(),flush=True)
    return ans if best else None
if __name__=='__main__':
    import sys
    idx=int(sys.argv[1]);n=int(sys.argv[2])
    q=solve([A1,A2][idx],[G1,G2][idx],n,rep=int(sys.argv[3]))
    print(q)

