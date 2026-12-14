"""Arb bounds for adjacent cylinders with nonzero Fourier momenta.
Uses the real-temperature trace seeds of isolate.tex and transition.tex.
No assumption of diagonal scattering.
"""
from flint import arb as a,ctx
from certificate import check
ctx.prec=192
w=2*a.pi()
s=w-a('.7')
def seed(b):
    return a('6.8e-13') if b==1 else a('2.15e-19')
def budget(b,j,q):
    m=2**j
    P=b*m
    z=(a('2.1')*seed(b))**m/a('2.1')
    l=-z.log()/(P*s)
    C=a('3.5')+P/100
    def cost(E):
        y=E/2+C
        def d(v):return (a('.25')+(y/v)**2).sqrt()
        return 2*y*d(q)/w,2*y*d(q)*(d(q)+2*d(2*q))/w**2
    check(l>a('4.8') and l<a('5.1') and a(3)/(2*(C+l/2))<a('.7')*P)
    U=z**(w/s)
    un=2000*P**2*z**((2*w-a('3.1'))/s)
    return tuple(un+(x+y)*U*(1+U) for x,y in zip(cost(l),cost(a(0))))
def verify():
    # Fourier norm from spatially averaged pressure
    check((a('11.045')*a(2)**(a(1)/15)+a(1)/48+a('2e-12')-a('11.033'))/9<a('.09'))
    check(2*(a('.09')+1/(9*a(1).exp()*a('.04')))<a('2.3'))
    check(2*2*(a('2.3')**3)*8<2000)
    for b,sq,cub in [(a(1),['3.16e-13','1.10e-13','7.03e-14','5.03e-14'],['5.46e-13','6.81e-14','2.97e-14','1.63e-14']),
                (a('1.55'),['2.36e-20','7.97e-21','4.94e-21','3.31e-21'],['6.25e-20','7.30e-21','2.89e-21','1.37e-21'])]:
        for n,t,h in zip((1,3,5,8),sq,cub):
            v1,v2=budget(b,0,n/b)
            print('P',b.str(4),'index',n,'two and three',v1.str(10),v2.str(10))
            check(v1<a(t) and v2<a(h))
        # Dyadic estimates for all later P, q >= 1/b.
        rate=-(a('2.1')*seed(b)).log()/b
        check(rate>a('27.1') and rate*w/s>a('30.45') and rate*(2*w-a('3.1'))/s>45)
        for j in (1,2,3):
            v1,v2=budget(b,j,1/b)
            P=b*2**j
            print('later',P.str(5),v1.str(8),v2.str(8))
            check(max(v1.upper(),v2.upper())<(-29*P).exp())
        # P>=16, Y(L)<=.4P, q>=.64, d<=.66P.
    P=a(16)
    check(a('6.05')+P/100<a('.4')*P)
    check(a('.25')+(a('.4')*P/a('.64'))**2<(a('.66')*P)**2)
    check(6*a('.4')*a('.66')**2/w**2<1 and 2*a('.4')*a('.66')/w<1)
    check(4*P**3*(-a('1.45')*P).exp()+2000*P**2*(-16*P).exp()<1)
    check(6*(a('.09')+1/(9*a(1).exp()*a('.04')))<7)
    print('Nonzero-frequency scalar checks passed.')
if __name__=='__main__':verify()


