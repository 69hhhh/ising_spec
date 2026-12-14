from tilt import *
from scipy.special import roots_legendre
p0=np.r_[p0,0,1,2,0,3,7,2,10,1,4,4,3,5,8,0,2]
def setup(nt=16,dx=.4,nx=3):
    global T,t,h,x,scale,smt,cost,tmin
    T=np.arange(nt)*.15+1.25
    t=np.tile(T,nx);tmin=t.min()
    h=np.repeat(np.arange(nx),len(T));x=h*dx
    scale=np.exp(t*8.65)
    smt0=np.loadtxt('../ising_spec1/tmp/twist_small.txt').T/1e22
    smt=np.stack([smt0[min(i,2),:nt]*np.exp(max(0,i*dx-.8)*10+min(0,i*dx-.4*min(i,2))*5) for i in range(nx)]).ravel()
    cost=scale*(3.6e-15*t+1.001*smt)
setup()
def kernel(E,p):
    E,p=np.broadcast_arrays(E,p)
    return np.exp((8.65-E[...,None])*t)*np.cos(x*p[...,None])
def integral(m,cut=13.75):
    m=np.atleast_1d(m)
    P=np.sqrt(np.maximum(0,cut**2-m*m))
    g,w=roots_legendre(52);p=(g[:,None]+1)*P/2
    E=np.hypot(m,p)
    return np.einsum('i,ijk,j->jk',w,kernel(E,p),P)
def total(A,cut=13.75):
    gs=(1+np.sqrt(5))/2
    C=2*np.cos(np.pi/30);D=2*gs*np.cos(7*np.pi/30)
    r,w=roots_legendre(120);r=(r+1)*np.arccosh(cut/(2*A))
    s=np.sin(np.pi/30*np.array([2,10,12]))[:,None]
    phase=-2*np.cosh(r)*np.sum(s/(np.sinh(r)**2+s*s),axis=0)
    c=integral(A*np.array([1,gs,C,D,2]),cut)
    return np.sum(c[:4],axis=0)-c[-1]/4+np.arccosh(cut/(2*A))/(2*np.pi)*(phase*w)@integral(2*A*np.cosh(r/2),cut)
def basis(E,n=13):
    E=np.atleast_1d(E)
    w=np.arange(n)*np.pi/(n-1)
    return (np.exp((8.65-E[:,None,None])*(t-tmin))*np.cos(w[:,None]*h)).reshape(-1,len(t))
def solve(M,cut=13.75,tail1=80,tail2=2000,loss=500,positive=1,eps=1.,nt=16,dx=.4,nx=3,Ewidth=1):
    setup(nt,dx,nx)
    n=len(t);K=len(p0)
    centers=(V[:K,0]+V[:K,1])/20000
    val0=V[:K,2]@kernel(centers,p0)
    ii,jj=np.triu_indices(7)
    mult=V[ii,2]*V[jj,2]*np.where(ii==jj,.5,1.)
    def pair(E):
        return (kernel(E,p0[ii]+p0[jj])+kernel(E,p0[ii]-p0[jj]))*.5
    midpoint=centers[ii]+centers[jj]
    val0-=mult@pair(midpoint)
    N=n+K+len(ii)+5
    J=np.eye(N)
    costO=np.zeros(N);costO[n:n+K]=V[:K,2];costO[n+K:n+K+len(ii)]=mult
    costO[-1]=1;rows=[];rhs=[]
    def constr(m,r=0):
        rows.append(m);rhs.append(np.full(len(m),r))
    def full(w):
        return np.pad(w,((0,0),(0,N-n)))
    for i in range(K):
        grid=centers[i]+Ewidth*(np.linspace(*V[i,:2]/1e4,7)-centers[i])
        diff=kernel(grid,p0[i])-kernel(centers[i],p0[i])
        constr(full(diff)-J[n+i])
    for d in np.linspace(-1,1,5):
        v=midpoint+Ewidth*d*(V[ii,1]+V[jj,1]-V[ii,0]-V[jj,0])/2e4
        constr(full(pair(midpoint)-pair(v))-J[n+K:n+K+len(ii)])
    for A in np.linspace(5.32729,5.33617,6):
        val=val0-total(A,cut)
        constr(full(val[None,:])-J[-1])
    constr(-full(integral(np.linspace(9.36,M,10),cut)),-1.)
    if positive:
        grid=np.r_[np.arange(5.22,11,.04),np.arange(11,16,.08),np.arange(16,36,.3),50,110]
        constr(-full(basis(grid)),-1.e-6)
    else:
        grid=np.arange(9.36,cut,.01)
        constr(-full(integral(grid,cut)))
    for E0,off,cb,cd in [(12.00,-5,tail2,tail1),(cut,-3,loss,loss*.4)]:
        E=np.r_[np.arange(E0,15,.035),np.arange(15,42,.13),70,115]
        r=full(basis(E)*np.exp(-tmin*(E0-8.65)))
        r=r-J[off]-np.repeat(np.exp(-2.75*(E-E0)),13)[:,None]*J[off+1]
        constr(r)
        costO[off]=cb;costO[off+1]=cd
    R=np.vstack(rows);y=np.concatenate(rhs)
    A=np.c_[R[:,:n],-R[:,:n],R[:,n:]]
    vec=np.r_[cost*eps,cost*eps,costO[n:]]
    den=np.maximum(1,np.abs(A).max(1))
    A/=den[:,None];y/=den
    sc=np.r_[np.tile(np.array([.001,.1,2,20,80,200,200,200,200,30,20,4,2,1,.1,.03])[:nt],nx*2),np.ones(K+len(ii))*.01,.001,.01,.01,.01,1.]
    for sct in [np.ones(len(vec)),np.sqrt(sc),sc]:
        opt=linprog(vec*sct*1e5,A_ub=A*sct,b_ub=y*1e3,method='highs-ds',bounds=[(0,None)]*(len(vec)-1)+[(None,None)],options={'dual_feasibility_tolerance':1.e-8,'primal_feasibility_tolerance':1e-6,'time_limit':20})
        if opt.success:
            sol=opt.x*sct/1e3
            print(M,opt.fun/1e8,'components',costO[-5:]*sol[-5:],cost*eps@(sol[:n]+sol[n:2*n]),costO[n:-5]@sol[2*n:-5],flush=True)
            w=sol[:n]-sol[n:2*n]
            print('err',np.max(A@sol-y),'cond',abs(w)@scale,'costs',w@val0,w@total(5.332,cut),flush=True)
            return w
        else:print(opt.message,flush=True)
if __name__=='__main__':
    for M in [10.45,10.61]:
       for l in [[900,2000,500],[20,400,100],[12,225,20]]:
            solve(M,13.75,*l)


