"""Rational checks for the three-A argument. Run from ising_spec3."""
from fractions import Fraction as Q
from math import prod, factorial
from pathlib import Path
import json
from cycles import sine,hi

def verify():
    # Causal half-strip. cosh(4)>27 by positive Taylor terms.
    assert sum(Q(4**(2*j),factorial(2*j)) for j in range(7))>27
    assert min(2-Q('.65'),Q('2.61')-Q('2.01')+Q('.65'))==Q('1.25')
    assert Q('1.25')**2-Q('.65')**2-1-Q('1.30')/27>Q('.09')
    print('Common causal gap 1.25, kernel at zero imaginary part > .09')
    # Relative magnetic spectral moment.
    p=Q('.929895')
    a=Q('5.32729')
    D=Q(675*81,8)
    assert (D/(2*p*Q('6.94')))**4 < a**15
    data=json.loads(Path('../ising_spec2/data/mass40.json').read_text(encoding='utf-8'))
    assert not data['words'][0]
    H=Q(data['H'][0][0])
    assert H==Q(45,8)
    assert Q(828209,140625)*H/(p*a*a)-1<Q('.26')
    # u^2 K0(u) <= sqrt(pi/2) u^(3/2) exp(-u) < 1.
    assert hi/2*Q(3,2)**3 < 1+3+Q(9,2)
    assert (Q(36,7)**2/Q('8.3'))**3>2**5
    assert Q('.875')**12>Q(1,5) and 15**3>5**5
    upper=(12*Q('6.94')*Q('.875')+Q('.26')*Q(3,5)*15)/Q('8.3')
    assert upper<Q('9.1')
    print('Moment of order 11/3 after removing the first atom < 9.1')
    # Minimum modulus of the Blaschke factors at T=i.
    m0=Q('414.5')
    assert 9*m0>56**2
    def term(h,c):
        s=sine(min(h,60-h)//2)[1]
        return (c-s)/(c+s)
    b=prod(term(h,1) for h in (2,12,20))
    b2=prod(term(h,28) for h in (2,12,20,30,40,48,58))
    assert b>Q('.015') and b2>Q('.74')
    print('Blaschke factors at i: b0 > .015 and remaining squared modulus > .74')
    # x=exp(w) >= 9 M, u=sinh(w)>4M. Angles are in radians.
    assert 9*m0-1/(9*m0)>8*m0
    assert 2*Q('2.036')>4 and m0*Q('.01')>Q('4.05')
    assert (1-Q(1,3*15**2)-Q('.01'))*(1-Q(4,15)**2/24)>Q('.96')
    # One annihilation pole, finite window x in [9M, 4096*9M].
    c=Q('.015')**2*Q('.74')/(48*hi)*4*Q('.96')**2*6*Q(3,4)
    lo6=c**6*(4*m0)**11/9
    assert lo6>Q('10.1')**6
    print('Forced three-particle moment on the finite window > 10.1')
    # Both annihilation residues, only q_x >= sqrt(3) and lambda < .04.
    m1=Q(300)
    assert 4*3/Q('.04')==m1 and 1<12*Q('.30')**2
    assert 9*m1-1/(9*m1)>8*m1 and 9*m1>50**2
    assert 4*4<9*m1*Q('.28')**4
    assert prod(term(h,25) for h in (2,12,20,30,40,48,58))>Q('.70')
    assert Q('.30')/(4-Q('.30'))<Q(1,12) and Q('4.05')<Q('.014')*m1
    assert (1-Q(1,432)-Q('.014'))*(1-Q(10,37)**2/24)>Q('.96')
    c2=2/Q('1.28')*Q('.015')**2*Q('.70')/(48*hi)*4*Q('.96')**2*6*Q(15,16)
    assert c2**6*(4*m1)**11/9>Q('10.3')**6
    print('Two-residue check with q_x >= sqrt(3), M > 300: lower bound > 10.3')
    print('All rational comparisons passed. Analytic inputs are not checked here.')

if __name__=='__main__':
    verify()

