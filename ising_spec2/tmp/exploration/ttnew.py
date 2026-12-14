import numpy as np,sys
from scipy.special import betainc,kv
from scipy.optimize import linprog
from twist import FC
from stepgate import gate
H,_,_,_=gate(22,12,7,.17,10.2,5)
from shell_bounds import tail,a,exp
V=np.loadtxt('../ising_spec1/tmp/gap_bands.txt')
p0=np.array([0,1,2,3,4,5,6,0,1,7,2,3,4,8,5,9,6])
T=np.arange(16)*.15+1.25
t=np.tile(T,3)
h=np.repeat(np.arange(3),len(T));x=h*.4
scale=np.exp(t*8.65)
tmin=t.min()
smt=np.loadtxt('../ising_spec1/tmp/twist_small.txt').T.reshape(-1)/1e22
cost=scale*(7.2e-15*t+2.001*smt)*.509
def kernel(E,p):
    E,p=np.broadcast_arrays(E,p)
    return np.exp((8.65-E[...,None])*t)*np.cos(x*p[...,None])
def ht(E,q=.141,P0=16):
    X=np.minimum(np.exp(-q*(E-5.229)),1.)
    return H(E)*np.prod([betainc(3*P,3*P+1,X) for P in P0*2**np.arange(10)],axis=0)
def late(q=.141,P0=16):
    rr=1.
    prod=1;tot=85;X=np.exp(-q*(10.458-5.229))
    for P in P0*2**np.arange(12):
        if P>P0:prod*=betainc(3*P,3*P+1,X)
        tot+=P*prod*np.exp(3.4e-9*P)
    return tot*2.181**2/2
def integral(m,q=.141,P0=16):
    p=np.linspace(0,9,901)
    E=np.hypot(m,p)
    return 2*np.trapezoid(kernel(E,p)*ht(E,q,P0)[:,None],p,axis=0)
def basis(E,n=15):
    E=np.atleast_1d(E)
    w=np.arange(n)*np.pi/(n-1)
    return (np.exp((8.65-E[:,None,None])*(t-tmin))*np.cos(w[:,None]*h)).reshape(-1,len(t))
def solve(M,q=.141,P0=16,extra=()):
    n=len(t);K=17
    # rows for each level uncertainty, 4 high energy envelopes, one mass, norm
    N=n+K+5
    J=np.eye(N)
    costO=np.zeros(N);costO[n:n+K]=V[:K,2]
    rows=[];rhs=[]
    def constr(m,r=0):
        rows.append(m);rhs.append(np.full(len(m),r))
    def full(w):
        return np.pad(w,((0,0),(0,N-n)))
    centers=(V[:K,0]+V[:K,1])/20000
    centre=kernel(centers,p0)
    for i in range(K):
        grid=np.linspace(*V[i,:2]/1e4,7)
        diff=kernel(grid,p0[i])-centre[i,:]
        constr(full(diff)-J[n+i])
    for A in np.linspace(5.32729,5.33617,5):
        val=V[:K,2]@centre-integral(A,q,P0)-integral(A*(1+np.sqrt(5))/2,q,P0)
        constr(full(val[None,:])-J[-1])
    costO[-1]=1
    for v in np.linspace(9.11,M,6):
        constr(-full(integral(v,q,P0)[None,:]),-1.)
    # f>0, scaled positive 
    grid=np.r_[np.arange(5.22,11,.03),np.arange(11,16,.1),np.arange(16,36,.3),50,110]
    constr(-full(basis(grid)), -1.e-5)
    if extra:
        mat=np.array([np.exp((t-tmin)*(8.65-e))*np.cos(h*np.arccos(y)) for e,y in extra])
        constr(-full(mat), -1.e-5)
    # U high envelope E>=10.575
    for j,P in enumerate([1.25,4]):
        costO[-5+j]=float(tail(a(P))*exp(a(P*10.5)))+(V[K:,2]@np.exp(-P*(V[K:,0]/10000-10.5)))
    E=np.r_[np.arange(10.575,15,.035),np.arange(15,46,.25),40,100]
    r=full(basis(E)*np.exp(-tmin*1.85))-J[-5]-np.repeat(np.exp(-2.75*(E-10.5)),15)[:,None]*J[-4]
    constr(r)
    # cost for double excitations. fit early via same high envelope + variable
    E=np.arange(10.458,10.575,.02)
    r=full(basis(E)*np.exp(-tmin*1.85))-J[-5]-np.repeat(np.exp(-2.75*(E-10.5)),15)[:,None]*(J[-4]+J[-3])
    constr(r)
    cb=sum(P/2*5.72**2*np.exp(.0164*P) for P in [1,2,4,8,16,32] if P<8)
    cd=sum(P/2*2.181**2*np.exp(3.4e-9*P) for P in [1,2,4,8,16,32] if P<8)
    costO[-5]+=cb;costO[-4]+=cd;costO[-3]=cd
    # late
    E=np.arange(10.458,17,.02)
    P=P0
    cutoff=H(E)*betainc(3*P,3*P+1,np.exp(-q*(E-5.229)))
    s=np.exp(-tmin*1.85+2.75*(E-10.5))*cutoff
    r=full(basis(E)*np.repeat(s,15)[:,None])-J[-2]
    constr(r);costO[-2]=late(q,P0)
    R=np.vstack(rows);y=np.concatenate(rhs)
    # split w. 
    A=np.c_[R[:,:n],-R[:,:n],R[:,n:]]
    vec=np.r_[cost,cost,costO[n:]]
    print('solve',A.shape,flush=True)
    # scaling
    den=np.maximum(1,np.abs(A).max(1)/3)
    A/=den[:,None];y/=den
    sc=np.r_[np.tile(np.array([.001,.1,2,20,80,200,200,200,200,30,20,4,2,1,.1,.03]),3*2),np.ones(17)*.2,.001,.01,.01,.01,1.]
    for sct in [sc,np.ones(len(vec)),np.sqrt(sc)]:
        opt=linprog(vec*sct*1e5,A_ub=A*sct,b_ub=y*1e3,method='highs-ds',bounds=[(0,None)]*(len(vec)-1)+[(None,None)],options={'dual_feasibility_tolerance':1.e-8,'primal_feasibility_tolerance':1e-6,'time_limit':20})
        print(opt.message,flush=True)
        if opt.success:
            sol=opt.x*sct/1e3
            print(opt.fun/1e8,sol[-5:],costO[-5:]*sol[-5:],cost@(sol[:n]+sol[n:2*n]),sol[2*n:2*n+K]@V[:K,2],flush=True)
            w=sol[:n]-sol[n:2*n]
            print('max err',np.max(A@sol-y),abs(w)@scale,np.max(abs(w)),flush=True)
            np.save('tmp/exploration/tilt'+str(M)+'_'+str(q)+'_'+str(P0),w)
            return w
if __name__=="__main__":
    extra=[]
    for i in range(6):
        w=solve(9.36,.137,32,extra)
        E=np.linspace(5.229,40,200001)
        P=np.polynomial.polynomial.polyval(np.exp(.15*(8.65-E)),w.reshape(3,-1).T)
        a1,b,c=P
        y=np.where(c>0,-b/(4*c),-np.sign(b)).clip(-1,1)
        L=a1+b*y+(2*y**2-1)*c
        kk=np.where((L<3.e-6)&(L<=np.roll(L,1))&(L<=np.roll(L,-1)))[0]
        print("worst",min(L),len(kk),flush=True)
        extra.extend(zip(E[kk],y[kk]))
        if not len(kk):break
    np.savetxt("data/tilt_upper.txt",w.reshape(3,-1),fmt="%.19f")
    H,v,L,N=gate(22,12,7,.17,10.2,5)
    np.savetxt("data/tilt_step.txt",v,fmt="%.18f")
