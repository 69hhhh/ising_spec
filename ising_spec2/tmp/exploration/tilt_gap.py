from tilt import *
def go(x0, limit):
    n=len(t);K=17;N=n+K+2
    J=np.eye(N);co=np.zeros(N)
    co[n:n+K]=V[:K,2];co[-2:]=[(limit-1)*5.72**2/2*np.exp(.0164*limit/2)+448.4,(limit-1)*2.181**2/2+5.8]
    rows=[];rhs=[]
    def add(w,r=0):
        rows.append(w);rhs.append(np.full(len(w),r))
    def full(w):return np.pad(w,((0,0),(0,N-n)))
    for i in range(K):
        grid=np.linspace(*V[i,:2]/1e4,5)
        add(full(kernel(grid,p0[i]))-J[n+i])
    E=np.r_[np.arange(5.03,9,.01),np.arange(9,18,.07),np.arange(18,33,.5),50,120]
    add(-full(basis(E)),-1.e-7)
    E=np.r_[np.arange(10.06,15,.035),np.arange(15,28,.25),40,100]
    add(full(basis(E)*np.exp(-tmin*1.85))-J[-2]-np.repeat(np.exp(-2.75*(E-10.5)),15)[:,None]*J[-1])
    # replace 8.65 by x0.
    grid=np.linspace(5.03,x0,4)
    add(-full(basis(grid)), -np.exp((x0-8.65)*tmin))
    R=np.vstack(rows);y=np.concatenate(rhs)
    A=np.c_[R[:,:n],-R[:,:n],R[:,n:]]
    vec=np.r_[cost,cost,co[n:]]
    D=np.r_[np.tile(np.exp(-t*(8.65-x0))*1000,2),np.ones(K),.0001,.0001]
    A*=D
    den=np.maximum(1.e-6,np.max(abs(A),axis=1)/1.e3)
    A/=den[:,None];y/=den
    opt=linprog(vec*D*1e5,A_ub=A,b_ub=y*1e4,method='highs-ds',options={'time_limit':30,'dual_feasibility_tolerance':1.e-8,'primal_feasibility_tolerance':1.e-6})
    if opt.success:
        sol=opt.x*D/1.e4
        w=sol[:n]-sol[n:2*n]
        print(opt.fun/1e9,cost@abs(w),sol[2*n:],w.reshape(3,16),flush=True)
        np.save('tmp/exploration/ttgap'+str(x0),w)
    else: print(opt.message)
go(float(sys.argv[1]),int(sys.argv[2]))

