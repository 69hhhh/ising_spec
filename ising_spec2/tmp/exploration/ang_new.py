from bgang import rows,np,sla
from anghyp import p,c,h,mult
def test(tag=2,K=780,tmin=1.05,dx=.076,dt=.074,Dmax=5.,xx=3.4,alpha=.02,beta=.08,nt=3,tail=.01):
    h0=np.minimum(h[:K],.022).copy()
    h0[:17]*=alpha
    def big(t,x):
        Z=np.cos(np.outer(x,p[:K]))*np.exp(-np.outer(t,c[:K]))*mult[:K]
        Z/=1+Z.sum(1)[:,None]
        d=t[:,None]*h0
        return np.hstack([Z*h0,Z*h0*d/2,Z*h0*d*d/6])[:,:nt*K]
    M=[];V=[];T=[];LL=[]
    for D in np.arange(tmin+.1,Dmax,dt):
        x=np.arange(0,min(xx,np.sqrt(D*D-tmin*tmin)),dx)
        if len(x)<4:continue
        t=np.sqrt(D*D-x*x)
        E,i=rows(D)
        r=2*np.pi/D
        z=np.cos(np.outer(x,i*r*r))*np.exp(-np.outer(t,E*r))*(1+(i>0).astype(float))
        z/=1+z.sum(1)[:,None]
        sh=.0012*(D/3)**3*beta*np.sqrt(1+np.arange(len(E)))
        d=t[:,None]*sh*r
        u=z*sh*r
        C=np.hstack([u,u*d/2,u*d*d/6,u*d*d*d/24])
        A=big(t,x)
        # floor for unknown energies and multiplet terms
        noise=np.exp(-c[K]*t)*tail+1.e-16*np.linalg.norm(A,axis=1)
        S=np.column_stack([A,C,np.diag(noise)])
        # condition high precision solve in normalized space
        U=np.eye(len(t))[1:];U[:,0]=-1
        U/=np.linalg.norm(U@S,axis=1)[:,None];F=U@S
        R=sla.qr(F.T,mode='economic')[1]
        P=sla.solve_triangular(R.T,U,lower=True)
        Y=P@S; D0=np.linalg.norm(Y,axis=1)[:,None];Y/=D0;P/=D0
        M.append(Y[:,:K*nt]);V.append(Y[:,K*nt:]);T.append(P)
        LL.append(np.linalg.norm(P,axis=1))
    R=sla.block_diag(*V)
    A=np.vstack(M)
    z=np.load(f'tmp/exploration/bgh2{tag}.npz');t=z['t'];x=z['x'];wt=z['w']
    v=(wt*t*np.exp(9*t))@big(t,x)
    T=sla.block_diag(*T)
    y=np.hstack([A,R])
    w=np.pad(v,(0,R.shape[1]))
    f,res,r,s=sla.lstsq(y.T,w,cond=1.e-13)
    w1=w-f@y
    print("case",tag,K,tmin,xx,alpha,beta,tail,"raw",np.linalg.norm(v,1),"out",np.linalg.norm(w1),np.linalg.norm(w1,1),np.linalg.norm(f@T,1),"n",r,flush=True)
    for _ in range(2):
        a=1/(1.e-5+abs(w1))**.5
        f=sla.lstsq((y*a).T,w*a,cond=1.e-13)[0]
        w1=w-f@y
    print(" final",np.linalg.norm(w1[:K],1),np.linalg.norm(w1[K:nt*K],1),np.linalg.norm(w1[nt*K:],1),np.linalg.norm(f@T,1),flush=True)
if __name__=='__main__':
    for b in [.1,.01,.001]:
        for m in [1.32,1.65]:
            test(tmin=m,beta=b,dt=.14,dx=.127,Dmax=4.4,xx=3.25,K=500)




