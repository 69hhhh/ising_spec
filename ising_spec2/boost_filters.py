"""q=8, P=4 fixed polynomials. The coefficients are specified by closed formulas."""
from nonzero_heat import a,w,check,budget,ctx
from flint import arb_poly
ctx.prec=384
def interval(x,y):return a(x).union(a(y))
def hyp(x):return (a(str(x))**2+64).sqrt()
a0,a1,b0,b1,c=map(hyp,['5.32729','5.33617','8.6197','8.6342','9.11'])
A=interval(a0,a1); B=interval(b0,b1)
x=(a0+a1)/2;y=(b0+b1)/2
t=a('.12')
def W(E,p):return (E*Y(E,p)).sqrt()
def Y(E,p):return a('.09')*p+1000*(E/1000).sinh()/9
def k(E,h):return (2*(h*(c-E)).exp()-1).acosh()
def ftest(h=a('.17'),H=a('.22'),n=9):
    def f(E):
        return (t*(x-E)).exp()*(1-(H*(y-E)).exp())/(1-(H*(y-x)).exp())*(n*k(E,h)).cosh()/(n*k(x,h)).cosh()
    N=(t*x).exp()*(1+(H*y).exp())/abs(1-(H*(y-x)).exp())*(n*(2*(h*c).exp()+1).acosh()).cosh()/(n*k(x,h)).cosh()
    tail=(t*(x-c)).exp()*W(c,16)/abs(1-(H*(y-x)).exp())/(n*k(x,h)).cosh()
    return f(A),f(B),N.log(),tail
def coeff(n,h,d):
    P=arb_poly([1])
    rs=[]
    for j in range(d):
        z=x+(a1-a0)/2*(a.pi()*(2*j+1)/(2*d)).cos()
        r=(-k(z,h)).exp()
        rs.append(r)
        P*=arb_poly([-r]+[(1-r*r)*r**(i-1) for i in range(1,n+1)])
    return [P[i] for i in range(n+1)],rs
def rt(n,h,d=5):
    p,rs=coeff(n,h,d)
    def poly(E):
        K=k(E,h)
        return sum(p[j]*((n-j)*K).cosh() for j in range(n+1))
    U=poly(y)
    # Bound the omitted Taylor terms of the inner function at radius 2.
    L=2**(-n)*math_prod((2+r)/(1-2*r) for r in rs)
    check(all(2*r<1 for r in rs))
    tail=(t*(y-c)).exp()*W(c,16)*(1+L)/U
    beta=(2*(h*c).exp()+1).acosh()
    N=(t*y).exp()*sum(abs(p[j])*((n-j)*beta).cosh() for j in range(n+1))/U
    # Taylor shift the polynomial to a small interval around A.
    X=arb_poly([2*(h*(c-x)).exp()-1,1])
    v0=arb_poly([1]);v1=X
    P=p[n]*v0+p[n-1]*v1
    for j in range(2,n+1):
        v0,v1=v1,2*X*v1-v0
        P=P+p[n-j]*v1
    def val(E):return (t*(y-E)).exp()*P(2*((h*(c-E)).exp()-(h*(c-x)).exp()))/U
    ra=max(abs(val(a0+(a1-a0)*interval(i,i+1)/64)).upper() for i in range(64))
    # Shift a second time to the centre of the B interval.
    P2=P(arb_poly([2*((h*(c-y)).exp()-(h*(c-x)).exp()),1]))
    rb=(t*(y-B)).exp()*P2(2*((h*(c-B)).exp()-(h*(c-y)).exp()))/U
    return ra,rb,N.log(),tail,L,U
def math_prod(v):
    t=1
    for x0 in v:t*=x0
    return t



def verify():
    check(b0-a1>a('2.14') and c-b1>a('.35') and a1<a('9.62') and b1<a('11.78'))
    check(1/c+a('.0005')<t)
    fa,fb,nf,tf=ftest()
    ra,rb,nr,tr,L,U=rt(30,a('.155'))
    for name,row in [('f(a), f(b), log norm, tail',[fa,fb,nf,tf]),
                     ('max |r(a)|, r(b), log norm, tail, series error, divisor',[ra,rb,nr,tr,L,U])]:
        print(name)
        for v in row: print(' ',v.lower().str(12),v.upper().str(12))
    check(abs(fa-1)<a('.009') and abs(fb)<a('7e-7') and nf<a('23.71') and tf<a('.000073'))
    check(ra<a('1.24e-7') and abs(rb-1)<a('.074') and nr<a('85.81') and tr<a('.000582'))
    check(L<a('3.14e-6') and U>9583)
    eta=a('1.26e-7')
    check(ra/fa<eta)
    check(a('.926')-eta*a('7e-7')>a('.9259') and a('1.074')+eta*a('7e-7')<a('1.075'))
    # Weights on both shells and inverse moment on the remaining support.
    alpha=a('.0223')*a('5.33617')/a0
    gamma=a('.00111')*a('8.6342')**2/b0
    lower=(a('.02056')*a('5.32729')*a('.00346')*a('8.6197')/(a1*b1)).sqrt()
    M=a('.00060')
    ft=(gamma*Y(b1,16)*a('7e-7')**2+M*a('.000073')**2).sqrt()
    rt0=M.sqrt()*(a('.000582')+eta*a('.000073'))
    f0=(alpha*Y(a1,16)*a('1.009')**2+ft**2).sqrt()
    r0=(gamma*Y(b1,16)*a('1.075')**2+rt0**2).sqrt()
    print('alpha gamma upper, sqrt product lower',*[u.str(10) for u in [alpha,gamma,lower]])
    print('full norms, difference norms at P=16',*[u.str(10) for u in [f0,r0,ft,rt0]])
    check(f0<a('.182') and r0<a('.150') and ft<a('1.80e-6') and rt0<a('1.43e-5'))
    # P >= 16. Squared moments use the plane estimate 2 exp(-29P).
    P=a(16)
    check(2*(a('4.77')+a('.72')*P)+a('.001')<3*P)
    check(a('85.81').exp()+eta*a('23.71').exp()<a(86).exp())
    check(a('.72')*a('9.62')<a('7.07') and a('.6')*a('11.78')<a('7.07'))
    eps=4*(a('.09')*P+a(1000)/9).sqrt()*(86+(a('7.07')-a('14.5'))*P).exp()
    print('norm loss for heat transfer at 16',eps.str(9))
    check(eps<a('1e-12'))
    check(a('14.5')-a('7.07')>7+a('.105'))
    check((110+(2*a('7.07')-29)*P).exp()<a('1e-50'))
    # All norms below include thermal errors.
    check(f0+a('1e-12')<a('.182') and r0+a('1e-12')<a('.150'))
    check(ft+a('1e-12')<a('1.80e-6') and rt0+a('1e-12')<a('1.43e-5'))
    check(budget(a(1),2,a(8))[1]<a('1.66e-54'))
    initial=a('109.52').exp()*(a('1.66e-54')+a(-29*8).exp())
    correct=2*eta*a('.182')**2
    adjust=2*(a('.150')*a('1.80e-6')+a('.182')*a('1.43e-5'))
    ratio=2*a('-3.36').exp()
    total=initial+correct+adjust/(1-ratio)+a('2e-50')
    gap=a('.991')*a('.9259')*lower*a('.0142')
    print('initial, correction, first shift, all errors, pole-free separation',
          *[v.str(11) for v in [initial,correct,adjust,total,gap]])
    check(initial<a('6.09e-7') and correct<a('8.4e-9') and adjust<a('5.75e-6'))
    check(total<a('6.81e-6') and gap>a('6.99e-5') and gap-total>a('6.30e-5'))
    print('Conditional test on the exact cylinder K4: K4 >= -0.0000630 suffices.')
    print('This script does not evaluate K4.')
if __name__=='__main__':verify()

