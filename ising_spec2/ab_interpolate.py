"""Two-point Hardy interpolation on the real line. All arguments are divided by A^2."""
from ab_sharp import *
from math import prod
def z(x):
    t=(1-x/den).sqrt()
    return (1-t)/(1+t)
def d(v,x):return (v-x)/(1-v*x)
def run():
    check(T*r>B('.00000148'))
    roots=[z(x*x) for x in (1,u,2*(B.pi()/30).cos(),2*u*(7*B.pi()/30).cos())]
    scales=[4,6,9,12]
    neg=[z(B(-x)) for x in scales]
    mass=B('5.32729').union(B('5.33617'))
    E1=(mass**2+64).sqrt()
    E2=((mass*u)**2+64).sqrt()
    arg=((E2-E1)**2-256)/mass**2
    y=z(arg)
    ratio=mass*(u/(E1*E2)).sqrt()
    pts=[z0]+roots+neg+[y]
    ell=logs_for(polynomials(),pts)
    O=[(x/2).exp() for x in ell]
    for n in (4,3):
        J=roots[:n]
        a=B('.144')*O[0].lower()*(1-z0**2).sqrt()*prod(d(x,z0) for x in J)/z0
        check(0<a and a<1)
        print('poles allowed',n,'normalized evaluation lower',a.str(9))
        def test(x):
            t=abs(d(x,z0))
            return a*(1-t*t).sqrt()-t*(1-a*a).sqrt()
        limits={4:[('.317','1.78'),('.848','8.58'),('.035','6.49'),('-.143','.626')],
                3:[('.327','.714'),('1.098','2.839'),('.473','1.583')]}
        check(a>B('.2036' if n==4 else '.4828'))
        for i,x in enumerate(J):
            C=O[i+1]*prod(abs(d(x,y)) for j,y in enumerate(J) if j!=i)
            C/=4*den*(1-x)/(1+x)**3*x*(1-x*x).sqrt()
            lo=test(x)/(C.upper() if test(x)>0 else C.lower())
            lb,ub=map(B,limits[n][i])
            check(C>0 and lo>lb and 1/C.lower()<ub)
            print('residue',i+1,'min signed, max absolute',lo.str(8),(1/C.lower()).str(8))
        for i,x in enumerate(neg):
            if n==4:continue
            C=O[i+5]*(1-x*x).sqrt()*prod(d(y,x) for y in J)/(-x)
            check(C>0 and test(x)/C.upper()>B(['.0424','.0318','.0221','.0164'][i]))
            print('spacelike',scales[i],(test(x)/C.upper()).str(9))
        if n==3:
            C=O[-1]*(1-y*y).sqrt()*prod(d(r0,y) for r0 in J)/(-y)
            lo=test(y)/C.upper()
            check(arg>B('-8.87') and arg<B('-8.81') and C>0 and lo>B('.02230') and ratio*lo>B('.0142'))
            print('q=8',arg.str(7),y.str(8),ratio.str(8),lo.lower().str(8),(ratio*lo).lower().str(8))
if __name__=='__main__':run()





