"""Rational and Arb inequalities for the mixed-shell Chebyshev expansion."""
from fractions import Fraction as F
from virasoro import need
from flint import arb, ctx

ctx.prec=140
def a(x):
    if isinstance(x,arb): return x
    v=F(x)
    return arb(v.numerator)/v.denominator

def ellipse():
    g=F('1.04'); f=F('.54'); rho=F(8,3)
    A=f*(rho+1/rho)/2
    B=f*(rho-1/rho)/2
    U=F('1.625')
    need(A==F('.82125') and B==F('.61875'))
    need(g-f==F(1,2) and U*U/2<g+f)
    need(1+U*U<2*(g+A-F('.04')) and g-A>0)
    # J is even and decreasing for nonnegative arguments. Floor lower bounds.
    p=arb.pi()/2
    K=2000
    lut=[]
    for j in range(1901):
        z=((p*j/K).tan()).asinh()
        J=2*((1+z)*(-z).exp()-(1+3*z)*(-3*z).exp()/9)/p**2
        lut.append(J)
    def lower(q):
        j=int(float(q)*K)+1
        need(j<len(lut) and q<a(j)/K)
        return lut[j]
    def v(t): return 2*t/(1+t*t)
    def k(t): return (1-t*t)/(1+t*t)
    N=400
    angles=[(a(v(F(i+1,N))),a(k(F(i,N)))) for i in range(N)]
    def root(x):return x.sqrt()
    margin=a(1)
    worst=a(0)
    n=400
    for i in range(-n,n):
        l=g+i*A/n
        r=l+A/n
        Y2=B**2*(1-F(min(i*i,(i+1)**2),n*n))
        # |Re sqrt(u^2-x^2)| increases with u, |Im x| and decreases with Re x>0.
        d=a(U*U-l*l+Y2)
        c=root((root(d*d+a(4*l*l*Y2))+d)/2)
        y=a(max(abs(l-F(1,2)),abs(r-F(1,2))))
        need(c*c+a(r*r)<a('1.9')**2 and c*c+(y+a('.5'))**2<a('1.9')**2)
        for v0,k0 in angles:
            D=(c*k0+y*v0-1).max(arb(0))
            first=D+v0/2
            second=abs(D-v0/2)
            worst=worst.max(first)
            margin=margin.min(lower(first)+lower(second)-k0)
    print("Ellipse semiaxes",A,B,"max |a| bound",worst,"J sum margin",margin)
    need(worst<a('.867') and margin>a('.037'))
    print("All mixed ellipse checks passed.")

def explicit():
    p=arb.pi()
    q=10**8
    r=a('.002')
    need(p*8*p/7*a(2)**(a(7)/4)<49)
    need(a('1.31')*p<5 and 2*(5+2*10000*7)<300000)
    need(a('5.34')*a('.0003')<r)
    need(a('.0001')*(q//2-1)>4000)
    need(a('.01')-4*r>0 and a('.99994')**2+a('.01')**2<1)
    need(a('.01')-8*r>-a('.008'))
    need(2/(p/2)**2<1)
    w=a('1.57')
    need(8*(-15*w).exp()*(15/w+1/w**2)<a('1e-8'))
    need(a('.037')*a('.04')-2*a('.00005')-a('.000221')>a('.001'))
    need(4*a('2.016').exp()+3<100 and a('2.901').exp()<100)
    need(25*100*24*p*p*10**12/a('5.322')**4<10**15)
    print('Explicit normalized M bound passed.')
    for n,e in [(48,'4.30e-6'),(64,'6.57e-13'),(100,'3.04e-28'),(160,'8.40e-54')]:
        b=F(16,5)*10**15*F(3,8)**(n+1)
        need(b<F(e))
        print('Degree',n,'normalized tail <',e)


if __name__=='__main__':
    ellipse()
    explicit()
