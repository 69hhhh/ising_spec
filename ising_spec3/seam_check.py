"""Exact bookkeeping in section 41. This does not test trace estimates."""
from math import factorial,comb
from fractions import Fraction as F
from itertools import product

def check():
    if not __debug__:raise RuntimeError('Use Python without -O')
    upper=list(map(F,'0.96 1.60 2.24 2.88 3.52 4.16 4.84'.split()))
    delta=F(1,10000)
    for j,(lo,hi) in enumerate(zip(upper,upper[1:]),start=1):
        eta=F(6**(j-1),10**12)
        K=hi+F('.02')
        assert 5*(1-delta)>K
        assert 4*eta<F('.005') and hi+F('.03')<F('4.96')
        assert K<lo+1-2*delta
        assert hi+F('.002')<min(2*lo,lo+1-delta)
        # The change of the maximum permitted transfer spread in a new atom.
        assert 4*eta+2*eta/2<6*eta
        print(j,'old',float(lo),'new',float(hi),'padded',float(K),'minimum slack',float(min(2*lo,lo+1-2*delta)-K))
    assert 4*6**6*F(1,10**12)<F('.001')
    assert F('9.60')<F('4.81')*2<F('4.83')*2<2*upper[-1]
    assert 10*(1-delta)>F('9.60')
    n=0
    for r,s in product(range(10),repeat=2):
        for i,j in product(range(r+1),range(s+1)):
            a=F(comb(r,i)*comb(s,j),factorial(r)*factorial(s))
            b=F(1,factorial(i)*factorial(j)*factorial(r-i)*factorial(s-j))
            assert a==b
            n+=1
        assert sum(F((-1)**i,factorial(i)*factorial(r-i)) for i in range(r+1))==int(r==0)
    print(n,'ordered two-copy split counts and inverse series: PASS')
    limits=list(map(F,('5.95','6.86','7.76','8.66','9.595')))
    dlist=list(map(F,('5.90','6.80','7.70','8.60')))
    prev=F('4.96')
    for j,(lo,hi,d) in enumerate(zip(limits,limits[1:],dlist)):
        assert hi-1+delta<d<lo and d-1<prev
        assert d/2<=F('4.30') and hi/3<F('4.30')
        assert hi<F('9.60') and (j+7)*(1-delta)>hi and int(hi)==j+6
        print('Band',float(lo),'->',float(hi),'rebuild',float(d),'slots',j+6)
        prev=d
    print('Widths PASS. Analytic estimates not tested.')

if __name__=='__main__':check()
