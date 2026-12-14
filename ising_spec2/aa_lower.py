"""Lower bound on the AAB pole with all four AB poles allowed."""
from null_hardy import series, polynomials, B, z, d, at, u, prod, den, check, fac

def run(W,M=65536):
    pi=B.pi()
    poles=[z(x*x) for x in (1,u,2*(pi/30).cos(),2*u*(7*pi/30).cos())]
    p=poles[0]
    A=B('5.32729').union(B('5.33617'))
    def O(q):
        r=abs(q)
        L=at(list(reversed(W[1:])),q)*q+W[0]/2
        L+=B(0,'1')*20*r**len(W)/(1-r)
        return B('.96')*((1+q)/2).sqrt()*L.exp()
    scale=4*den*(1-p)/(1+p)**3*p*(1-p*p).sqrt()/(O(p)*prod(d(x,p) for x in poles[1:]))
    print('residue scale',scale.str(9))
    v0=B(1)/32
    X=Y=Z=B(0)
    lam=B('.36')
    for i in range(M):
        y=v0+(1-v0)*B(i).union(B(i+1))/M
        x=y*y
        w=(1+y)*(1+u*y)
        q=-(1-y)*(1-u*y)/w
        e=d(q,p)
        K=B(15*9)/8*u.sqrt()/A*(1-x)**2/(w*w*(1-q*q).sqrt()*O(q)*prod(d(c,q) for c in poles))
        def h(a,b):
            return 2*y*x**a*(1-x)**b*B(fac(a+b+1))/(fac(a)*fac(b))
        b=K*(h(24,18)-lam*h(5,35))*(1-v0)/M
        x0=b*(1-e*e).sqrt()
        X+=x0
        Y+=x0*e
        Z+=abs(b)*e*e
    for a,b in [(24,18),(5,35)]:
        err=B(10**6)*2*B(fac(a+b+1))/(fac(a)*fac(b))*v0**(2*a+1)/(2*a+1)
        X+=B(0,1)*err
        Y+=B(0,1)*err
        Z+=B(0,1)*err
    print('constant, first, higher',*[q.str(9) for q in (X,Y,Z)])
    check(X>0)
    low=scale*(B('.6208')-lam*B('.2976')-abs(Y)-Z)/X
    print('residue lower',low.lower().str(10))
    h=(2*pi/5).sin();g=(pi/3).sin()
    rhs=2*(2*pi/5).tan()*(h+g)/(h-g)
    lhs=B('.470')**2*2*pi*u*B(675*81)/8/(4*A**2*h**2)
    print('coupling lower, two pairs upper',lhs.lower().str(10),rhs.str(10))
    check(low>B('.470') and lhs>148 and rhs<132)
if __name__=='__main__':run(series(polynomials()))


