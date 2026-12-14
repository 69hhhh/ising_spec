"""Scalar error allowances for a nonzero-momentum cylinder matrix element."""
from flint import arb as a,ctx
from certificate import check
ctx.prec=160
def verify():
    t=a('.07')
    c=a('11.045')*((2/t)**(a(1)/15)+t/15)
    print('pressure constant',c.str(10))
    check(c<a('13.9'))
    N=a(65536)
    tail=81*a(451)/(16*a('.92'))*(1-76/N)**(-a(5)/3)*a(3)/5*(N-1)**(-a(5)/3)
    elem=2*a('2.01')*a('.13')*a('6.3e-11')+a('2.01')**2*a('2e-12')+a('1e-13')
    print('Gram tail, coefficient and summed error',tail.str(10),elem.str(10),(tail+81*3689*elem).str(10))
    check(a(77)*a('8e-13')<a('6.3e-11') and tail+81*3689*elem<a('.00005'))
    # Transfer from the stored basis including rotation error
    check(a('.0066')+a('.00006')/a('1.50')**2+2*a('1.8')*a('.00001')/a('1.50')+a('.000001')<a('.082')**2)
    m=a('.082')/(1-a('.013')/a('2.14'))
    check(m<a('.084') and m*a('1.8').sqrt()<1)
    alpha=(1-a('.30')/(a('.93')*31-a('14.4'))-a('7.26')*a('.084')**2)/9
    print('coercivity',alpha.str(11))
    check(alpha>a('.102'))
    dh=a('.013')*a('.0136')/a('1.5')+a('1e-5')*a('3.6')+a('1e-5')
    check(dh<a('.00017'))
    # State error <=1e-6 for the two low Ritz vectors
    lift=a('1.8').sqrt()*(dh+a('1e-6')/9)+a('6.1').sqrt()*a('1e-6')/9
    w=(a('.000435')+a('.00006')*(a('.126')+a(1)/9)**2+a('1e-7')).sqrt()+lift
    print('linear bound',w.str(10))
    check(w<a('.0214'))
    bound=a('.00925')+a('.0214')**2/(2*a('.102'))
    print('uniform cylinder bound',bound.str(10))
    check(bound<a('.0115') and bound+a('.0027')<a('.0142'))
if __name__=='__main__':verify()


