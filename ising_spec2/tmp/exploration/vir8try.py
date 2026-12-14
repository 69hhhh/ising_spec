from scipy.special import roots_legendre,kv
from scipy.optimize import linprog
import numpy as np
from pathlib import Path
from scipy.interpolate import CubicSpline
def do(M,T=np.arange(1,3.4,.2),nx=7,dx=.24,eps=1.,Mi=10.68,cut=15.8,tail=15.,c0=14.94,pos=13.85,Ewidth=1.,corr=True,top=.5,save=None):
    t=np.tile(T,nx);tmin=t.min()
    h=np.repeat(np.arange(nx),len(T));x=h*dx
    D=np.hypot(t,x)
    z0=np.loadtxt('../ising_spec1/tmp/twist_small.txt')/1e22
    R=np.exp(CubicSpline(1.25+np.arange(16)*.15,np.log(z0[:,0]))(np.minimum(3.5,D))*t/D)
    cost=eps*np.exp(9*t)*R*.14
    def kernel(E,p,scale=9):
        E,p=np.broadcast_arrays(E,p)
        return np.exp((scale-E[...,None])*t)*np.cos(x*p[...,None])
    def integral(m):
        m=np.atleast_1d(m);P=np.sqrt(np.maximum(0,cut**2-m*m))
        g,w=roots_legendre(48);p=(g[:,None]+1)*P/2
        E=np.hypot(m,p)
        return np.einsum('i,ijk,j->jk',w,kernel(E,p),P)
    def total(A):
        gs=(1+np.sqrt(5))/2
        C=2*np.cos(np.pi/30);D=2*gs*np.cos(7*np.pi/30)
        c=integral(A*np.array([1,gs,C,D,2]))
        res=np.sum(c[:4],axis=0)-c[-1]/4
        for i,gs1,ss in [(1,1,[2,10,12]),(2,gs,[6,8,12,14])]:
            if A*(1+gs1)>cut:continue
            r,w=roots_legendre(90);m0=np.arccosh(((cut/A)**2-1-gs1**2)/(2*gs1))
            r=(r+1)*.5*m0;s=np.sin(np.pi/30*np.array(ss))[:,None]
            phase=-2*np.cosh(r)*np.sum(s/(np.sinh(r)**2+s*s),axis=0)
            res+=i*m0/(4*np.pi)*(phase*w)@integral(A*np.sqrt(1+gs1**2+2*gs1*np.cosh(r)))
        return res
    p,k,l,u=np.loadtxt('data/virial_levels.txt').T
    K=sum(l<=tail*1e4)
    W=2.-(p==0)
    c=(l[:K]+u[:K])/2e4;half=Ewidth*(u[:K]-l[:K])/2e4
    a,b=np.triu_indices(K);use=(c[a]+c[b]-half[a]-half[b]<=tail)
    a,b=a[use],b[use];m=W[a]*W[b]*np.where(a==b,.5,1.)
    def pair(v):
        return .5*(kernel(v,p[a]+p[b])+kernel(v,p[a]-p[b]))
    P0=pair(c[a]+c[b])
    val=W[:K]@kernel(c,p[:K])-m@P0
    n=len(t)
    N=n+K+len(a)+6
    rows=[];rhs=[];J=np.eye(N)
    obj=np.r_[np.zeros(n),W[:K],m,np.zeros(5),1.]
    def constr(mat,r=0):
        rows.append(mat);rhs.append(np.full(len(mat),r))
    def full(w):
        return np.pad(w,((0,0),(0,N-n)))
    for r in [-1.,-.5,.5,1.]:
        f=kernel(c+r*half,p[:K])-kernel(c,p[:K])
        df=pair(c[a]+c[b]+r*(half[a]+half[b]))-P0
        if corr:
            dfa=pair(c[a]+c[b]+r*half[a])-P0
            dfb=pair(c[a]+c[b]+r*half[b])-P0
            np.add.at(f,a,-dfa*(m/W[a])[:,None])
            np.add.at(f,b,-dfb*(m/W[b])[:,None])
            df-=dfa+dfb
        constr(full(f)-J[n:n+K])
        constr(-full(df)-J[n+K:-6])
        if corr:constr(full(df)-J[n+K:-6])
    for A in np.linspace(5.32729,5.33617,4):
        constr(full((val-total(A))[None,:])-J[-1])
    constr(-full(integral(np.linspace(Mi,M,12))),-1.)
    if Mi>10.68 or M<c0:
        constr(-full(integral(np.arange(10.68,c0,.12))))
    w=np.arange(17)*np.pi/16
    def basis(E):
        return (np.exp((9-E[:,None,None])*(t-tmin))*np.cos(w[:,None]*h)).reshape(-1,n)
    E=np.r_[np.arange(pos,16,.065),np.arange(16,22,.22),np.arange(22,40,.8),75]
    constr(-full(basis(E)),-1.e-5)
    E=np.r_[np.arange(tail,17,.075),np.arange(17,25,.18),np.arange(25,50,.8),95]
    constr(full(basis(E)*np.exp((9-tail)*tmin))-J[-6]-np.repeat(np.exp(-2.9*(E-tail)),17)[:,None]*J[-5])
    obj[-6:-4]=[W[K:]@np.exp(-g*(l[K:]/1e4-tail)) for g in [tmin,tmin+2.9]]
    E=np.r_[np.arange(11.,17,.055),np.arange(17,25,.22),np.arange(25,50,.8),95]
    H=np.minimum(1,1/(1+np.exp((c0-E)*5.5)))
    r=full(basis(E)*np.repeat(H*np.exp((9-10.5)*tmin),17)[:,None])
    diff=np.repeat((1-np.exp(-.3*(E-10.458)))**2,17)
    constr(r-J[-4]-diff[:,None]*J[-3])
    obj[-4:-2]=np.array([290,88])*top
    E=np.arange(cut-.32,cut+.5,.032)
    H=1/(1+np.exp((E-c0)*16))
    constr(full(basis(E)*np.repeat(H*np.exp((9-10.5)*tmin+(1.75-tmin)*(E-10.5)),17)[:,None])-J[-2])
    obj[-2]=12600
    R=np.vstack(rows);y=np.concatenate(rhs)
    A=np.c_[R[:,:n],-R[:,:n],R[:,n:]]
    vec=np.r_[cost,cost,obj[n:]]
    den=np.maximum(1,np.abs(A).max(1))
    A/=den[:,None];y/=den
    sc=np.r_[np.clip(.02/np.tile(cost,2),.00001,1.e5),np.ones(K+len(a))*.02,1.e-5,.0001,.001,.003,.00001,1.]
    print('shape',A.shape,M,T[0],nx,'tails',obj[-6:-4],flush=True)
    for sct in [np.sqrt(sc),sc,np.ones(len(sc))]:
        opt=linprog(vec*sct*1e5,A_ub=A*sct,b_ub=y*1e3,method='highs-ds',bounds=[(0,None)]*(len(vec)-1)+[(None,None)],options={'dual_feasibility_tolerance':3.e-8,'primal_feasibility_tolerance':1.e-6,'time_limit':40})
        if opt.success:
            sol=opt.x*sct/1e3
            print(M,opt.fun/1e8,'components',obj[-6:]*sol[-6:],cost@(sol[:n]+sol[n:2*n]),obj[n:-6]@sol[2*n:-6],flush=True)
            ww=sol[:n]-sol[n:2*n]
            print('err',np.max(A@sol-y),'cond',abs(ww)@np.exp(9*t),'costs',ww@val,ww@total(5.332),flush=True)
            if save:np.savez('tmp/exploration/'+save,w=ww,sol=sol,t=t,x=x)
            return ww
        else:print(opt.message,flush=True)
if __name__=='__main__':
 for m in [11.85,13.22]:
    for kw in [dict(),dict(T=np.arange(.8,3.5,.18),nx=9,dx=.2),dict(T=np.arange(.8,3.5,.18),nx=9,dx=.2,eps=.05,Ewidth=.08)]:
        do(m,**kw)

