
"""Scalar constants in the uniform finite-cutoff reduction. No vacuum solve."""
from nonzero_heat import check,a,w
def verify():
    check(a('11.045')*4+a('2e-12')<45)
    check(a(64)-45*10**(a(1)/15)>8)
    check(a(64)-a('11.033')*4+a(1)/96<20)
    check(a(64)-a('11.045')*4+a(1)/96-a('2e-12')>19)
    # N = 2^288 is a physical energy cutoff; D0 <= 4N in critical units.
    N=a(2)**288
    eps=N**(-a(15)/16)
    low=(eps+45*eps**(-a(1)/15)/64)
    high=(eps+45*eps**(-a(1)/15)/N)
    eta=a(16)*N**(-a(7)/16)
    check(low<N**(a(1)/16) and high<=47*eps and 2*(low*high).sqrt()<eta)
    rad=a(1)/(4096*eta)
    check(rad>a(2)**109 and rad<a(2)**111)
    check(8*eta*26<a('.01'))
    check(a(2)/36+1/a(4096)<a('.1'))
    circle=8*(1+(21+a('.25'))/a('.25'))
    ray=8*(1+a(2).sqrt()+(21+a('.2'))*a(50).sqrt())
    check(circle<700 and ray<1230)
    proj=a('.25')*700/(1-a(700)/4096)
    heat=2*a(2).sqrt()/w*(a('.2')*a('4.77')).exp()/a('.12')*1230/(1-a(1230)/4096)
    check(proj<220 and heat<20000)
    check(a('1.87')+a('4.77')<7 and a('1.75').exp()<6)
    bound=16*220*a('.1')**3*20000**2*6
    check(bound<a('9e9'))
    # Analytic dependence is even under changing off-diagonal signs.
    err=a('9e9')*a('109.52').exp()/(rad**2-1)
    check(err<a('2.1e-9'))
    check(a('6.99e-5')-a('6.81e-6')-err>a('6.30e-5'))
    print('Circle and ray majorants',circle.str(10),ray.str(10))
    print('Projection and heat kernel',proj.str(10),heat.str(10))
    print('Uniform per-time bound',bound.str(8))
    print('Physical cutoff 2^288, radius',rad.str(10),'error',err.str(9))
    print('The cutoff is enormous. This does not test the finite matrix inequality.')
if __name__=='__main__':verify()

