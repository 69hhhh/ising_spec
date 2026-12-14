from tilt import *
def go(x0, limit,extra):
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
    add(-full(basis(E)),-5.e-7)
    if extra:
       mat=np.array([np.exp((t-tmin)*(8.65-e))*np.cos(h*np.arccos(y)) for e,y in extra])
       add(-full(mat),-5.e-7)
    E=np.r_[np.arange(10.06,15,.035),np.arange(15,28,.25),40,100]
    add(full(basis(E)*np.exp(-tmin*1.85))-J[-2]-np.repeat(np.exp(-2.75*(E-10.5)),15)[:,None]*J[-1])
    # replace 8.65 by x0.
    grid=np.linspace(5.03,x0,4)
    add(-full(basis(grid)), -np.exp((x0-8.65)*tmin))
    er=np.linspace(x0,5.308,12)
    rows.append(-full(basis(er)))
    rhs.append(-np.repeat(np.exp((er-8.65)*tmin-80*(er-x0)),15))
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
        print(opt.fun/1e9,sol[-2:],cost@abs(w),flush=True)
        return w
    raise ArithmeticError(opt.message)
extra=[]
x0=float(sys.argv[1])
for i in range(12):
    w=go(x0,int(sys.argv[2]),extra)
    E=np.linspace(5.03,27,200000)
    P=np.polynomial.polynomial.polyval(np.exp(.15*(8.65-E)),w.reshape(3,-1).T)
    a1,b,c=P
    y=np.where(c>0,-b/(4*c),-np.sign(b)).clip(-1,1)
    L=a1+b*y+(2*y**2-1)*c
    kk=np.where((L<3.e-7)&(L<=np.roll(L,1))&(L<=np.roll(L,-1)))[0]
    print("worst",min(L),len(kk),flush=True)
    extra.extend(zip(E[kk],y[kk]))
    if not len(kk):break
np.savetxt("tmp/exploration/gg"+str(x0)+".txt",w.reshape(3,-1),fmt="%.18f")
