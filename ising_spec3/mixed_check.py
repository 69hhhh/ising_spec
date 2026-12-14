"""Large A branches of the mixed-chirality BF versus AAY test.
All interval computations are with Arb. Coordinates are documented in mixed.tex."""
import windows as w
from flint import arb as a,ctx
from math import comb
from functools import cache
from collections import Counter
ctx.prec=128
def M(i,j=1):return w.val(w.r(i,j))
Z,O=a(0),a(1)
err=a('0','1e-24')


orders=(7,11,13,17,19,23,29)
def box(lo,hi):
    lo,hi=a(lo),a(hi)
    b=a((lo+hi)/2,(hi-lo)/2)
    assert lo in b and hi in b
    return b
def avoids(x):
    return x.is_finite() and 0 not in x
def hcoef(j,k):return (-1)**k*(j*comb(j-k,k)//(j-k))
@cache
def coefficients(i):
    U=M(i)
    D={}
    for j in orders:
        # Newton power sum H_j(1,t) based at 1/U^2
        D[j]=[sum(hcoef(j,k)*comb(k,l)/U**(2*(k-l)) for k in range(l,j//2+1))
               for l in range(j//2+1)]
    return U,{j:M(i,j) for j in orders},D
def equations(i,mode,b1,b2,b3,side=0,sign=1):
    # complex numbers x + i sqrt(w) y
    U,q,H=coefficients(i)
    if mode=='polar':
        k,r,c=b1,b2,b3
        # T=r(k+i sqrt(w)), sin(theta)=-r sqrt(w)/(U-eta)
        w=1-k*k
        eta=err*c
        h=(-r/(U-eta))
        u=(1-h*h*w).sqrt()
        S=(U*u+c,h*(U+err*c))
        h=(u,h)
    else:
        t,w,c=b1,b2,b3
        u=(1-w).sqrt()
        h=(u,O)
        if mode=='center':
            # lambda=b1, slope=b3, c=lambda*C, real(l)=lambda*L
            C,L=(sign,b3) if side==0 else (b3,sign)
            d=(C,err*C)
            e=(L,err*C)
            c=t*C
            S=(U*u+c,U+d[1]*t)
            T=(U*u+t*L,-U+e[1]*t)
        else:
            S=(U*u+c,U+err*c)
            T=(t,-U+err*c)
    def mul(x,y):return x[0]*y[0]-w*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
    def add(x,y):return x[0]+y[0],x[1]+y[1]
    def scale(x,y):return x[0]*y,x[1]*y
    def inv(x):
        b=1/(x[0]**2+w*x[1]**2)
        return x[0]*b,-x[1]*b
    def ps(x):
        t=[(O,Z),x]
        for j in range(2,30):t.append(mul(t[j//2],t[(j+1)//2]))
        return t
    if mode=='center':
        # E=(W-U^2)/lambda, D=(1/W-1/U^2)/lambda
        E=add(mul(d,T),mul(e,scale(h,U)))
        D=scale(mul(E,inv(add((U*U,Z),scale(E,t)))),-1/U**2)
        delta=scale(D,t)
        s0=scale(h,U)
        A=[(Z,Z),(O,Z)]
        s0j=s0
        for j in range(2,30):
            A.append(add(mul(A[-1],S),s0j))
            s0j=mul(s0j,s0)
        sj=ps(S)
        for j in orders:
            R=(Z,Z)
            for v in H[j][:0:-1]:R=add((v,Z),mul(R,delta))
            # H(1/U²)=U_j/U^j. Difference of P_j from U_j h^j divided by lambda.
            f=add(scale(mul(d,A[j]),q[j]/U**j),mul(mul(sj[j],R),D))
            if avoids(f[1]+err):return j
        return 0
    if mode=='taylor':
        disc=add(mul(S,S),scale(mul(S,inv(T)),-4))
        if disc[0]>0:
            R=((disc[0]+(disc[0]**2+w*disc[1]**2).sqrt())/2).sqrt()
            I=disc[1]/(2*R)
            A=scale(add(S,(R,I)),a('.5'))
            B=scale(add(S,(-R,-I)),a('.5'))
            if (A[0]>a('1.7') and B[0]**2+w*B[1]**2<a('1.1')**2 and
                w*A[1]**2<a('.05')**2*A[0]**2):
                return -1
        D=inv(mul(S,T))
        center=D[0].mid()
        E=(D[0]-center,D[1])
        hj=ps(h)
        sj=ps(S)
        for j in orders[:4]:
            v=[a(hcoef(j,k)) for k in range(j//2+1)]
            for i1 in range(1,len(v)):
                for k in range(len(v)-2,i1-2,-1):v[k]+=v[k+1]*center
            G=(Z,Z)
            for z0 in reversed(v):G=add((z0,Z),mul(G,E))
            f=mul(sj[j],G)
            if avoids(f[1]-q[j]*hj[j][1]+err):return j
        return 0
    if mode=='polar':
        # r^floor(j/2) H_j(S,S/T)
        P=[(2*O,Z),S]
        V=mul(S,(k,-O))
    else:
        P=[(2*O,Z),S]
        V=mul(S,inv(T))
    p=O
    hp=h
    for j in range(2,30):
        A=mul(S,P[-1])
        if mode=='polar' and j%2==0:
            A=scale(A,r)
            p*=r
        P.append(add(A,scale(mul(V,P[-2]),-1)))
        hp=mul(hp,h)
        if j in orders and avoids(P[-1][1]-p*(q[j]*hp[1]+err)):return j
    return 0
def run(i,mode,lo,hi,axis=None,cap=100000,verbose=True,side=0,sign=1):
    queue=[(lo,hi,0)]
    bins=Counter()
    md=0
    while queue:
        L,H,k=queue.pop()
        v=equations(i,mode,*[box(x,y) for x,y in zip(L,H)],side,sign)
        bins[v]+=1
        if v:continue
        if k>100 or bins[0]>cap:
            print('stop',i,mode,bins,k,L,H,flush=True)
            return False
        if axis is None:j=max(range(3),key=lambda j:(H[j]-L[j])/(hi[j]-lo[j]+1e-40))
        else:j=axis(L,H)
        M=(L[j]+H[j])/2
        assert L[j]<M<H[j]
        A=H.copy();A[j]=M
        B=L.copy();B[j]=M
        queue.extend([(L,A,k+1),(B,H,k+1)])
        md=max(md,k)
    if verbose:print('pass',i,mode,side,sign,bins,md,flush=True)
    return True





def regions():
    # All subdivision endpoints are binary floats; the intervals include BOTH
    # endpoints.  Overlap the initial boxes and test all required margins.
    g=a.pi()/30
    assert (g.sin()+a('1e-10'))**2 < a(.0111)
    assert a('.002')<a(.0021)
    assert (a(.2)**2+a(.0111)*a('3.01')**2).sqrt()<a(.405)
    assert abs(box(1.59,1.642)-M(2)*(1-box(0.,.0111)).sqrt())<a(.045)
    def axis(L,H):
        return max(range(3),key=lambda j:(H[j]-L[j])*[1,4,1][j])
    for i in (2,5):
        assert run(i,'polar',[-1.,0.,-.0021],[1.,.405,.0021],
                   lambda L,H:0 if H[0]-L[0]>2*(H[1]-L[1]) else 1)
        for lo,hi in ([(-32.,-.2),(.2,1.59),(1.642,32.)] if i==2 else
                      [(-32.,-.2),(.2,32.)]):
            assert run(i,'taylor',[lo,0.,-.0021],[hi,.0111,.0021],axis)
    for sign in [-1,1]:
        for side in [0,1]:
            assert run(2,'center',[0.,0.,-1.],[.045,.0111,1.],side=side,sign=sign)
    print('Intervals: -1 denotes the analytically excluded large real root case.')

def scalar():
    import bootstrap as bt
    g=a.pi()/30
    assert a(1905).sqrt()>43
    for i in (2,5):
        U=M(i)
        assert U>a('1.618') and U<3 and bt.mass(i)==bt.reduce60(
             bt.Counter(29*k for k in bt.words[i]))
        assert M(i,7)*(-1 if i==2 else 1)>0
        for j in orders:assert abs(M(i,j))>a('.33') and abs(M(i,j))<3
    assert bt.mass(2)==bt.plus(bt.mass(1,6),bt.mass(1,-6))
    assert bt.mass(5)==bt.plus(bt.plus(bt.mass(1,2),bt.mass(1,-2)),bt.mass(1))
    for j in orders:
        assert abs(M(5,j)*(j*g).sin()-(3*j*g).sin())<a('1e-29')
    assert a('1.618')-a(3)/1905-a('2.575')/43-O/16>a('1.49')
    r=a('1.49')
    assert (5*a('3.01')/r**23+4*a('3.01')/r**29)<a('.002')
    for j in (7,11,17,29):
        assert j*(1-(j*a('.0021'))**2/6)>j/a('1.01')
    assert (29*a('.05').asin()).sin()/a('.05')>19
    assert 29*a('.05').asin()<a.pi()/2
    # Small b: initial bound on the large input's phase.
    p0=(3*7*r**(7-29)+2*11*r**(11-29))*a('3.03')/a('.33')
    p1=(3*7*(a('3.03')/16**28+3/O/16**6)+
        2*11*(a('3.03')/16**28+3/O/16**10))/a('.33')
    assert p1/(1-p0)<a('2e-5')
    p2=(3/O/16**16+a('3.03')/16**28)/(a('.33')/a('1.01')-a('3.03')/r**12)
    assert p2<a('1e-18') and (p2+1/O/16**28)*a('3.03')/r**28<a('1e-21')
    # Large b: phase of Q is negligible even relative to the 1/p correction.
    Y0,Y1=a('2.418'),a('2.575')
    assert a('1.618')/(Y1+35*O/43)>a('.47')
    assert a('.47')*1905>890
    assert a('1.618')/(Y1+35*O/890)>a('.61')
    assert a('.61')*1905>1160 and a(5).sqrt()>2
    assert 3/(Y0-35*O/1160)<a('1.3')
    e=9*(35*O/1160)/Y0/(Y0-35*O/1160)
    for i in (2,5):
        for y in (Y0,Y1):
            dist=abs(M(i)**2/y-y)
            assert dist-e>a('.7') and dist+e<a('1.7')
    assert M(2)<Y0<Y1<M(5)
    assert (9*a(4)/a('.33'))*(16*O/1905)**23<a('1e-42')
    assert 2*a('1.3')*(100**29+90)*a(1905)**-27/19<a('1e-29')
    # S, T and the inverse Newton recurrence.
    assert (32/O/100 + 20/O/100**2 + 6/O/100+80/O/100**2)<1
    assert 17*abs(M(2,17))/(a('1.01')*M(2))>6
    assert 17*29/(19*r**12)<1
    assert (3*29+29*a('1.1')**28*3+1)/(19*a('1.7')**22-29*a('1.1')**28/a('1.7')**6)<a('.001')
    # Last contraction.
    f=lambda x:7-56*x+112*x**2-64*x**3
    df=lambda x:-56+224*x-192*x**2
    for k in range(100):
        u=a(111)*(a(k)+a('.5','.5'))/10**6
        assert M(2,7)*f(u)-M(2)*f(M(2)**2*u)<-5
        assert M(5,7)*df(u)-M(5)**3*df(M(5)**2*u)>500
    A=a('1.7')
    assert (3*29+29*a('1.1')**28*3+1)/(19*A**28-29*a('1.1')**28)<a('3e-5')
    # Weighted ratios used for D+E<=.0001
    eps=a('.0001')
    assert 1/(a('1.618')-eps)<a('.63')
    for k in [7,11,13,17,19,23,29]:
        assert (1+eps)**(k+1)<a('1.01') and (1-eps)**(-k-1)<a('1.01')
    assert a('.0111')*(6+eps+9*(2+eps))/(1-eps)**2<a('.4')
    assert 29*a('1.01')*(1+3*30/(1-eps))+3*11400*a('.4')<500000
    assert 7*a('1.01')*(1+3*8/(1-eps))+3*126*a('.4')<1000
    assert 3*11400*10<500000
    assert 500000/(19*A**28)<a('.01') and 500000/(19*A**22)<a('.23')
    assert 500000/(19*a(1905)**28)<a('1e-80')
    assert 29/(19*r**28)<a('.0001') and 2*29/(19*r**12)<a('.03')
    assert 500000/(a(1905)**16*2)<a('1e-44')
    print('Mass, angle, error and contraction estimates PASS')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    scalar()
    regions()
    print('Mixed BF / AAY check PASS')


