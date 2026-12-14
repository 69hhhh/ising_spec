"""Two-channel phase bound. Rational inputs, ball enclosures throughout."""
from ad6_hardy import *
from flint import acb
def intphase(j,b,T,T1,y):
    d=(T1-T).sqrt()
    a=(T1-y).sqrt()
    H=d/(2*b.sqrt())
    K=[s(t) for t in [(2,10,12),(6,8,12,14)][j]]
    def integral(k):
        def func(t,analytic):
            v=t.sin()
            c=t.cos()
            x=H*v
            sh=2*x*(1+x*x).sqrt(analytic=analytic)
            def atan(v):
                l=acb(1)+1j*v
                m=acb(1)-1j*v
                return (l.log(analytic=analytic)-m.log(analytic=analytic))/(2j)
            if k==0:val=B.pi()*(1-j)/2+sum(atan(sh/q) for q in K)
            elif k==1:val=-b*sh/2
            elif k==2:
                z=1+2*x*x+sh
                val=(1+j)*z**5/4
            return 2*a*d*v/(a*a-d*d*c*c)/B.pi()*val
        q=acb.integral(func,0,B.pi()/2,abs_tol=1e-16,rel_tol=1e-16)
        check(q.imag.contains(0) and q.real.rad()<B('1e-12')*(1+abs(q.real)))
        return q.real
    return [integral(i) for i in range(3)]
def coeff(j,h0,b,T,tab,m=8192):
    ctx.prec=160
    T1=T+2*b*(h0.cosh()-1)
    rho=T/T1
    def z(s):
        v=(1-s/T1).sqrt()
        return (1-v)/(1+v)
    yy=[B(1),u**2,C**2]+([] if j else [B(0)])
    ps=[z(a) for a in yy]
    fac=B(675*81)/8*B.pi()*(1+j)*b/T1
    l=(1-b)**2/T1
    L=[B(0)]*len(ps)
    maxerr=B(0)
    dt=B.pi()/m
    for i in range(m):
        c=(dt*(2*i+1)/2).cos()
        v=(1+c)/2
        c1=(dt*B(i).union(B(i+1))).cos()
        x=(1+c1)/2
        h,p,g,gg,e=tab[max(0,min(len(tab)-1,int(float((rho*v).mid())*len(tab))))]
        d0,d1=rho*v-h,rho*x-h
        y=p(d1)
        if not y>0:raise ArithmeticError((j,i,'nominal',y))
        err=e(d1)
        maxerr=max(maxerr,(err.upper()/y.lower()).sqrt().upper())
        f=(p(d0)*fac/((1-l*v)*(1-rho*v)).sqrt()).log()
        f0=(y*fac/((1-l*x)*(1-rho*x)).sqrt()).log()
        ratio=g(d1)*rho/y
        f1=ratio+l/2/(1-l*x)+rho/2/(1-rho*x)
        f2=gg(d1)*rho*rho/y-ratio*ratio+l*l/2/(1-l*x)**2+rho*rho/2/(1-rho*x)**2
        for k,q in enumerate(ps):
            den=1+q*q-2*q*c1
            r=4*q/den
            deriv=(1-q*q)/den*((f2+2*r*(f1+r*f0))*x*(1-x)-(f1+r*f0)*c1/2)
            L[k]+=((1-q*q)/(1+q*q-2*q*c)*f+B(0,abs(deriv).upper())*dt**2/24)/m
    print('relative error',maxerr.str(9),flush=True)
    check(maxerr<B('.1'))
    co=[]
    for y,x,hh in zip(yy,ps,L):
        val=((1-x*x)/4).sqrt()*(hh/2).exp()
        if j:val*=dist(z(D**2),x)
        if y>0:val/=4*T1*(1-x)/(1+x)**3*x
        t,g,e=intphase(j,b,T,T1,y)
        co.append((low*(1-maxerr)*val*t.exp(),g,e))
    print('coeff',[(a.str(9),b.str(8),c.str(6)) for a,b,c in co],flush=True)
    return co
def bound(AA0,AB0,h0,left,right,nsteps):
    def ref(j):
        t=prod((s(j)+s(k))/(s(j)-s(k)) for k in (2,10,12) if k!=j and k!=30-j)
        return t*2*(B.pi()*j/30).tan() if j in (2,12,20) else t
    jobs=(6,8,12,20)
    base=[(s(j),ref(j)) for j in jobs]
    k0=(2*B.pi()*8/(675*81)).sqrt()/B.pi()
    neg=B(1e10)
    left=B(str(left));right=B(str(right))
    where=None
    for i in range(nsteps):
        l=left+(right-left)*B(i).union(B(i+1))/nsteps
        r=l/(8*s(10))
        check(r*h0.exp()<1)
        e=l*r**4
        err=B(0,(e/(1-r*r*(2*h0).exp())).upper())
        err0=B(0,(e/(1-r*r)).upper())
        t6,t8,r12,r20=[f*(-l*a+err0).exp() for a,f in base]
        def expan(q):
            z,w,d=q[2]
            return [a/z*((b-w)*l+(d-c)*err).exp() for a,b,c in q]
        def cost(q):
            z,w,d=q[2]
            return (-w*l-d*err).exp()/z
        AA=expan(AA0);AB=expan(AB0)
        h=(r12*t6).sqrt()
        g=r20.sqrt();m=r12.sqrt()
        aa=[AA[0]*k0*s(20)*g,-AA[1]*k0*s(12)*m*u*u,AA[2]*s(2)*m/(u.sqrt()*s(14)*t8*g),-AA[3]*8/135]
        ab=[-AB[0]*k0*u.sqrt()*s(24)*m,AB[1]*k0*u.sqrt()*s(18)*u*u*h,-AB[2],B(0)]
        k=-ab[2]/aa[2]
        a,b,c=[-(ab[t]+k*aa[t])/(cost(AB0)+k*cost(AA0)) for t in [0,1,3]]
        lo=a*B('.9717')+b*B('.19360')+c
        if i in (0,nsteps-1):
            print('cell',l.str(6),a.str(7),b.str(7),lo.str(9))
        if lo.lower()<neg:neg=lo.lower();where=l
        check(a<0 and b>0 and k>0)
    print("lower",neg.str(9),"at",where.str(7),flush=True)
    check(neg>1)
def job():
    ctx.prec=832
    H,G7=grams()
    cov=covariance(G7)
    data=json.loads(Path('data/ad_phase.json').read_text())
    for h,left,right in [('1.5',.08,.348),('2.5',.05,.08),('3.5',.04,.05)]:
        print('h',h,flush=True)
        ans=[]
        
        for j,c in enumerate(data[h]):
            ctx.prec=832
            ans.append(coeff(j,B(h),*matrix(j,c,H,G7,cov)))
        bound(*ans,B(h),left,right,24000)
if __name__=='__main__':job()
