"""Two-charge exclusion of complex AAZ solutions. No values of unknown static charges are supplied."""
from math import comb
from fractions import Fraction as Q
from sympy import Poly, symbols, Rational
from split_check import mass, w

def G(j,x):
    return 2*sum(comb(j,2*k)*x**k for k in range(j//2+1))

def check():
    if not __debug__:raise RuntimeError('run without -O')
    a=w.arb
    A,B,C,D,F,M,H,J=mass.values()
    x=symbols('x')
    for i in range(1,9):
        for j,cap in ((7,'1.50'),(11,'2.08')):
            assert 0<abs(w.val(w.r(i,j)))<a(cap)
    assert w.val(w.r(7,11)) < -a('1.088')
    assert w.val(w.r(3,7))>a('1.486') and w.val(w.r(2,11))>a('1.618')
    assert -a('.748')<w.val(w.r(8,7))<-a('.747')
    assert abs(w.val(w.r(8,11)))<a('.548') and w.val(w.r(8,11))<-a('.547')
    assert H-1<J-B and J-B< J-1 and J-B>2*D-2
    assert J-2*D+2>a('1.9736') and 2*D-2<a('2.81')
    assert J*(2*D-2)<a('13.45') and 2*J*a('2.436')>a('23.30')
    assert 2*D-2>a('2.808') and J<a('4.784')
    r0=Rational(915,1000)
    def lower(r):return Q('0.9868')+Q('1.404')*(1-r)
    U=(Rational(748,1000)+Rational(3,2)*r0**7)/lower(r0)**7
    V=(Rational(548,1000)+Rational(208,100)*r0**11)/lower(r0)**11
    P=Poly(G(7,x)**2/U**2+G(11,x)**2/V**2-2,x)
    assert P.degree()==10 and P.eval(0)>0 and P.count_roots()==0
    print('Sturm',P.degree(),P.count_roots(),'U,V',float(U),float(V))
    for j in (7,11):
        f=Poly(G(j,x),x)
        assert f.diff().count_roots(-Rational(57,1000),Rational(12,1000))==0
        assert f.diff().eval(0)>0
    def xlow(r,h):
        return 1-4/(Q('1.9736')**2-Q('13.45')*(1-r)**2/r+Q('23.30')*(h*h/2-h**4/24))
    assert xlow(Q('.915'),0)>Q('-.057')
    assert xlow(Q('.915'),Q('.15'))>Q('.012')
    assert G(7,Q('.012'))*lower(1)**7>Q('2.248')
    assert Q('1.9736')**2-Q('13.45')*Q('.085')**2/Q('.915')>Q('3.788')
    assert 4*Q('13.45')*(1/Q('.915')-Q('.915'))/Q('3.788')**2<Q('.67')
    assert Q('2.81')/Q('1.9736')<Q('1.425')
    # tan(psi)>=.85*phi, atan(.85*phi)>.80*phi on this interval.
    k=Q('2.436')*Q('.915')
    assert k*(1-Q('.15')**2/6)/(Q('4.784')-k*(1-Q('.15')**2/2))>Q('.85')
    assert Q('.85')-Q('.85')**3*Q('.15')**2/3>Q('.80')
    assert 7*Q('1.425')*Q('.15')< Q('1.57')
    assert 42-140*Q('.057')-14*(Q('.67')*Q('.15'))**2>33
    assert 70+42*Q('.012')<71 and 33*Q('3.5')>71*Q('.67')
    assert 2*7*Q('.8')*7/22>Q('3.5')
    # lower cosine bound on [0,1.50] from alternating Taylor series
    def cmin(h):
        z=(7*Q('1.425')*h)**2
        return 1-z/2+z*z/24-z**3/720
    worst=(Q(99),0,0)
    for i in range(915,1000):
        r,R=Q(i,1000),Q(i+1,1000)
        l,h=Q('-.057'),Q('.012')
        # Fifth-degree polynomial G11 is increasing on this interval.
        limit=-(Q('.548')+Q('2.08')*R**11)/lower(R)**11
        for _ in range(18):
            y=(l+h)/2
            if G(11,y)<limit:l=y
            else:h=y
        # If limit is below G11(-.057), the trivial lower endpoint remains valid.
        for a0 in range(60):
            phi,top=Q(a0,400),Q(a0+1,400)
            lo=max(l,xlow(r,phi))
            if lo>=Q('.012'):continue
            assert G(7,lo)>0 and cmin(top)>0
            value=(Q('.747')+G(7,lo)*lower(R)**7*cmin(top))/R**7
            worst=min(worst,(value,i,a0))
            assert value>Q('1.50'),(i,a0,float(value))
    print('Grid 85 x 60, lower bound',float(worst[0]),'attained in cell',*worst[1:])
    print('PASS. Exclusion under specified norm bounds, no test of the actual extra directions.')
if __name__=='__main__':check()

