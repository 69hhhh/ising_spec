"""Rational upper bounds used in the critical strip comparison. Standard library only."""
from fractions import Fraction as Q
from math import factorial
from check import A, I


def atan_bounds(q):
    s = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(12))
    return s, s+Q(1,25*q**25)


def log_bounds(x):
    # x >= 1. 2 atanh((x-1)/(x+1)) using positive terms.
    assert x>=1
    if x>=2:
        k = (x.numerator//x.denominator).bit_length()-1
        a,b=log_bounds(x/2**k)
        return a+k*log2[0],b+k*log2[1]
    v=(x-1)/(x+1)
    a=2*sum(v**(2*j+1)/(2*j+1) for j in range(14))
    return a,a+2*v**29/(29*(1-v*v))


def exp_ge(x,n=18):
    return sum(x**k/factorial(k) for k in range(n))


def exp_le(x,n=18):
    return exp_ge(x,n)+x**n/factorial(n)/(1-x/(n+1))


def sin_lo(x):
    return sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(8))


def sin_hi(x):
    return sin_lo(x)+x**17/factorial(17)


def cos_lo(x):
    return sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(8))


def cos_hi(x):
    return cos_lo(x)+x**16/factorial(16)


def ceilq(x):
    return Q(-(-x.numerator*10**8//x.denominator),10**8)


def floorq(x):
    return -ceilq(-x)


def mass(f,gamma,r):
    c=lambda n:r(2*f(n*gamma))
    b=c(6)
    m=[Q(1),b,c(1),r(b*c(7)),r(b*c(4)),r(b*c(1))]
    return m+[r(m[1]*m[3]),r(m[2]*m[3])]


def dims(s):
    return [1+s,2+s,2+2*s,3+2*s,5+3*s,5+4*s,9+6*s,16+12*s]


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Do not disable Python assertions.")

    # Compute log 2 directly with rational argument 1/3.
    t=Q(1,3)
    a=2*sum(t**(2*j+1)/(2*j+1) for j in range(14))
    log2=a,a+2*t**29/(29*(1-t*t))
    a,b=atan_bounds(5)
    c,d=atan_bounds(239)
    lo,hi=Q(314159265,10**8),Q(314159266,10**8)
    assert lo<16*a-4*d<16*b-4*c<hi
    gl,gh=lo/30,hi/30
    ml,mh=mass(cos_lo,gh,floorq),mass(cos_hi,gl,ceilq)
    sl,sh=Q(14142135,10**7),Q(14142136,10**7)
    assert sl*sl<2<sh*sh
    assert dims(sh)[-1]<exp_ge(Q(7,2))
    assert dims(sl)[0]>Q(12,5)
    integ=[]
    for m,q in zip(ml,dims(sl)):
        L=ceilq(log_bounds(q*q/(q*q-1))[1])
        assert 0<L<1
        integ.append(ceilq(L*(1+log_bounds(1/L)[1])/(2*m*cos_lo(gh))))
    P=[[0]*8 for _ in I]
    B=[[0]*8 for _ in I]
    R=[[int(i==j) for j in I] for i in I]
    for k in range(1,30):
        factor=ceilq((1/sin_lo(k*gl) if k<15 else 1 if k==15 else sin_hi((30-k)*gh))/lo)
        B=[[B[i][j]+factor*R[i][j] for j in I] for i in I]
        P,R=R,[[sum(A[i][h]*R[h][j] for h in I)-P[i][j] for j in I] for i in I]
    lim=[ceilq(mh[i]*sum(B[i][j]*integ[j] for j in I)) for i in I]
    assert max(lim)<13
    print("Upper bounds for d_i (s_i-d_i), rounded up to 1e-5:",
          [float(Q(-(-x.numerator*10**5//x.denominator),10**5)) for x in lim])
    assert Q(21,10)**15>2**16 and log2[0]>Q(69,100)
    r=Q(14,100)
    assert hi/64/(1-(hi/64)**2/2)/r<Q(36,100)
    assert Q(36,100)**2<Q(13,100)
    for arg,D in ((4,Q(57,100)),(17,Q(8,5))):
        assert (r/lo+r*r/4)*(Q(11,10)*arg+Q(7,2))/log2[0]<D
        bound=Q(12,5) if arg==4 else exp_ge(Q(4))
        assert bound*(1/exp_le(D)-Q(13,100))>1
    assert 13/(17*Q(99,100))<Q(78,100)
    assert exp_ge(Q(16))*(1/exp_le(Q(78,100))-(sh-1))>1
    print("Small disk and large strip Schwarz bounds PASS")


    # Annulus estimates. p(n) <= 2^(n-1) for n>=1.
    for y,d,lower in ((80,8,Q(35,100)),(40,26,Q(74,100))):
        e=1/exp_ge(Q(y),120)
        part=1+e/(1-2*e)
        exc=((1+sh/exp_ge(Q(y,16),50)+1/exp_ge(Q(y,2),80))*part-1)/2
        assert 2/exp_le(Q(y,48),40)-2*exp_le(Q(26,d),40)*exc>lower**2
    assert 12**16 < (11*Q(13,10))**15
    assert Q(13,10)*r/lo < Q(58,1000)
    for arg,lower in ((8,Q(12,5)),(26,exp_ge(Q(8))*Q(35,100))):
        assert lower*(1/exp_le(Q(58,1000)*arg)-Q(13,100))>1
    assert Q(74,100)/exp_le(Q(1,2)) > Q(44,100)
    assert exp_ge(Q(25))*(Q(44,100)-(sh-1))>1
    print("Annulus lower bounds and both half-strip tests PASS")

    q=1/exp_ge(Q(12),50)
    et=(1+1/exp_ge(Q(6),40))*(1+q/(1-2*q))-1
    assert 1/exp_le(Q(1,4),30)-exp_le(Q(26,8),40)*et>Q(84,100)**2
    print("Two-spectator annulus y=12 lower bound PASS")
