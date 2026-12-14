"""Integer identities and rational margins for the matrix phase and entropy bounds."""
from fractions import Fraction as F
from itertools import product
from math import factorial
import bootstrap as b
from cone import R, A, I, J, Z, combine, mul, build
from cycles import sine

def check():
    coeff=build()
    N=Z
    for h in range(1,30):
        N=combine(1,N,1,R(h))
    assert mul(combine(2,I,-1,A),N)==combine(2,I,0,Z)
    V=combine(1,N,-1,I)
    assert [V[i][1] for i in range(4)]==[4,7,8,10]
    mini=b.apply_all(b.divisors(dict.fromkeys([2,10,12,18,20,28],1)))
    for i,k in product(J,repeat=2):
        assert sum(mini[i+1,k+1][1:30])==2*V[i][k]
        assert all(mini[i+1,k+1][h]==mul(A,R(h))[i][k] for h in range(1,30))
    for j in J:
        Bj=tuple(tuple(coeff[str(i+1)+str(k+1)][j] for k in J) for i in J)
        assert Bj[0]==I[j]
        assert mul(Bj,A)==mul(A,Bj)
        assert all(Bj[i][k]==coeff[str(k+1)+str(j+1)][i] for i,k in product(J,repeat=2))
        for l in range(1,30):
            product_matrix=mul(Bj,R(l))
            assert all(product_matrix[i][1]==sum(coeff['2'+str(j+1)][a]*R(l)[i][a]
                                                 for a in J) for i in J)
        BjN=mul(Bj,N)
        assert all(4*BjN[i][k]>=N[0][j]*N[i][k] for i,k in product(J,repeat=2))
        assert all((BjN[i][1]>N[i][1])==(j!=0) for i in range(4))
        # The sine-weighted column sum equals a mass product modulo Phi_60.
        for i in range(4):
            raw=b.Counter()
            for h in range(1,30):
                c=mul(Bj,R(h))[i][1]
                raw[h]+=c
                raw[-h]-=c
            ref=b.Counter()
            for h in range(1,30):
                ref[h]+=R(h)[0][j]
                ref[-h]-=R(h)[0][j]
            for a in (i+1,2):ref=b.mul(ref,b.Counter(b.words[a]))
            assert b.reduce60(raw)==b.reduce60(ref)
        print('Seed',j+1,'winding increment on i2, i=1..4:',*[BjN[i][1] for i in range(4)])
    assert sum(sine(h)[0]*R(h)[0][0] for h in range(1,30))>F('2.036')
    assert min(sum(sine(h)[0]*R(h)[0][j] for h in range(1,30)) for j in J)>F('2.036')
    assert 2*sine(14)[0]>1 and 2*sine(9)[0]>F('1.618')
    assert F('2.036')*F('1.618')>F('3.29')
    def exp_bounds(x):
        s=sum(x**l/factorial(l) for l in range(40))
        return s,s+x**40/factorial(40)/(1-x/41)
    assert exp_bounds(F('5.31'))[1] < F('203.6')
    assert F('1.3')/2>2/F('3.14') and exp_bounds(F('2.71'))[0]>15
    v=1/exp_bounds(F(8))[0]
    assert 2*(1+v)/(1-v)**2<F('2.01')
    assert 15*F('3.29')/2>F('2.01')*10
    assert 8*F('.36')**2>1
    print('Minimal divisors, winding, sine weights, tail margins, entropy fraction PASS')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    check()
