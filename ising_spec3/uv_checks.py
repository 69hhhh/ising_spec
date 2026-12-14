"""Exact inequalities in the high-rapidity CDD tests. Standard library only."""
from fractions import Fraction as F
from math import factorial, gcd
from itertools import combinations
from cycles import sine

def certify():
    cnt=0
    low=1
    for n in (4,6):
        for row in combinations(range(15),n):
            if any(sum((-1)**j for j in row if j%m==t)
                   for m in (3,5) for t in range(m)):continue
            cnt+=1
            for d in (0,2):
                low=min(low,sum(sine(d+2*j)[0] for j in row)/n)
    assert cnt==16 and low>F('.506')
    assert 2*sum(sine(i)[0] for i in (1,11))>F('2.036')
    assert 2*sum(sine(i)[0] for i in (7,13))>F('2.036')
    assert 2*sum(sine(i)[1] for i in (2,10,12))<F('4.05')
    assert F('2.036')**2*100>F('414.5')
    assert F('20.359')**2<F('414.5') and F('2.013')**2>F('4.05')
    assert (F('20.359')-F('2.013'))**2>336
    assert 2*F('.929895')**2-1>F('.729')
    print('16 cycles, mean sine >',float(low)-1e-12,'; mass and norm gaps: PASS')
    # Bound the log series on each interval [t-.001,t], with t=lambda*sinh(w).
    L=4
    U=0
    for k in range(2801,3201):
        t=F(k,1000)
        v=(2*t+F('.04')**2/(2*t))/F('8.144')
        assert v<1
        err=F('8.144')*(sum(v**j/j for j in range(7,60) if gcd(j,30)==1)
                            +v**60/(60*(1-v)))
        L=min(L,t-F('.001')-err)
        U=max(U,t+err+F('4.05')*F('.04')/F('2.8'))
    print('400 subintervals: phase between',float(L)-1e-12, 'and',float(U)+1e-12)
    assert L>F('2.697') and U<F('3.568')
    # cos(d)>=1-d^2/2 for |d|<=0.445, and pi in (3.14159,3.14160).
    assert F('3.14160')-L<F('.445') and U-F('3.14159')<F('.445')
    assert 1-F('.445')**2/2>F('.90')
    # width of asinh(3.2/lambda)-asinh(2.8/lambda) for lambda<.04
    assert F('.4')/F('3.201')>F(1,16)+F('.04')
    assert F('3.201')**2>F('3.2')**2+F('.04')**2
    # e^(5.02) < 160 implies asinh(80)>5.02
    x=F('5.02')
    assert sum(x**n/factorial(n) for n in range(30))+x**30/factorial(30)/(1-x/31)<160
    assert sum(F(5)**n/factorial(n) for n in range(20))>145
    print('cos < -0.90 and rapidity grid coverage: PASS')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('checks require Python without -O')
    certify()

