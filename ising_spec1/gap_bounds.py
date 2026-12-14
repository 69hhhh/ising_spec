"""Companion computations for the two-sided Schur refinement in subthreshold.tex."""
from shell_bounds import (a,exp,arb,arb_poly,need,Path,isqrt,cache,tail,binlow,
                         rng,f,P,shifted,bands)

def upper():
    B=[list(map(int,l.split())) for l in Path('tmp/gap_bands.txt').read_text().splitlines()]
    need(len(B)==len(bands()))
    for (l,h,n),(l0,h0,n0) in zip(B,bands()):
        need(l>=l0 and h<=h0 and n==n0)
    need(B[0][0]==53274)
    U=arb(0)
    for i,j,k in B:
        if not j:
            need(i>=120000)
            U+=k*(a('2e-6') if i>=139900 else a('6.2e-6'))
        else:
            mx=arb(0)
            for z in range(i,j):mx=mx.max(f(rng(z,z+1)/10000))
            U+=k*mx
    U+=a('.000157')*tail(a('1.25'))*exp(a('1.25')*a('10.5'))
    print('Initial upper',U.upper())
    need(U<a('10.1643'))
    for tm,bd in [('1.25','5.71'),('4','2.18')]:
        t=a(tm)
        Z=(sum(k*exp(-t*a(i)/10000) for i,j,k in B)+tail(t))*exp(t*a('5.25'))
        need(Z<a(bd))
    floor=sum(k*exp(-2*(a(j)/10000-a('5.25'))) for i,j,k in B if j)
    print('Scaled trace at 2, lower',floor)
    need(floor>a('3.503'))
    need(exp(a("10.5"))*((1+a("3.503")*exp(a("-10.5"))).log()-a("7e-15"))>a("3.50"))
    need(4*a("3.6e-15")*exp(21)<a(".001"))
    for i in range(100600,300000,2):
        E=rng(i,i+2)/10000
        # f times exp(1.25(E-10.5)), avoiding exponential growth.
        lhs=exp(-a('1.25')*a('1.85'))*shifted(P,exp(a('.15')*(a('8.65')-E)))
        rhs=a('.000187')-a('.000305')*exp(-a('.75')*(E-a('10.5')))+a('.001285')*exp(-a('2.75')*(E-a('10.5')))
        need(lhs<rhs)
    need(a('.000187')-a('.000305')*exp(-a('.75')*a('19.5'))>a('.000157'))
    early=sum(a(p)/2*(a('.000187')*a('5.72')**2*exp(a('.0164')*p)
          -a('.000305')*a('3.50')**2+a('.001285')*a('2.181')**2*exp(a('3.4e-9')*p)) for p in (1,2,4,8))
    late=a('.044435')*(a('2.181')/a('2.23'))**2
    print('Pair estimates',early,late)
    need(U+early+late+a('.00368')<a('10.279'))


def lower():
    # Energy mesh 1/4000. All subsequent lower sums use integers only.
    scale=10**12
    def down(x):
        v=max(0,int(float(x.lower()*scale))-200)
        if v:need(x*scale>v)
        return v
    n=4000; top=9800*4
    F=[0]*top; B=[0]*(top+1)
    for i in range(5310*4,top):
        F[i]=down(f(rng(i,i+1)/n))
    for i in range(5308*4,top+1,16):
        E=a(i)/n
        x=exp(-a('.141')*(E-a('5.03')))
        need(x>a('.5') and x<1)
        q=(4*x*(1-x))**(3*16)
        z=a(1)
        for j in range(4,14):
            if q<a('1e-10'):break
            z*=binlow(x,3*2**j)
            q=q*q
        need(q<a('.001'))
        B[i-15:i+1]=[down(z*(1-q/(1-q)))]*16
    # B covers the full upper momentum endpoint. F is the smaller cell value.
    def score(m0,m1):
        total=0
        for j in range(0,top,2):
            lo=isqrt(m0*m0+j*j)
            hi=isqrt(m1*m1+(j+2)**2)+1
            if hi>top:break
            total+=min(F[lo:hi])*B[hi]
        return a(4*total)/(n*scale**2)
    # The last interval also covers A = 5.3371.
    I=min([score(m,m+4) for m in range(5327*4,5338*4,4)],key=lambda v:float(v))
    b,c,d=[score(4*m,4*m) for m in [8385,8640,8780]]
    print('Curve costs',I,b,c,d)
    need(I>a('9.41278') and b>a('.87011') and c>a('.50617') and d>a('.36377'))
    need(I+b>a('10.279') and I+c+d>a('10.279'))

def ratios():
    need(a('5.3274')-a('.000105')>a('5.32729'))
    u=(a('11.00112')+a(1)/24)*8/15
    need(a('4.836459')*u<a('5.3371')**2)
    need(a('12.674894')*u<a('8.640')**2)
    need(a('8.385')/a('5.3371')>a('1.571'))
    need(a('8.640')/a('5.32729')<a('1.622'))

if __name__=='__main__':
    ratios()
    upper()
    lower()
    print('All refined mass comparisons passed.')

