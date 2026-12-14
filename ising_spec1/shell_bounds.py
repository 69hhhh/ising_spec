"""Arb comparisons for second_shell.tex. First run shell_cylinders.py."""
from virasoro import need
from flint import arb,arb_poly,ctx
from pathlib import Path
from math import isqrt,comb
from functools import cache
ctx.prec=176
def a(s):
    return s if isinstance(s,arb) else arb(str(s))
def exp(x):return a(x).exp()
def rng(l,r):return a(l).union(a(r))
def shifted(P,x):
    return P(arb_poly([x.mid(),1]))(x-x.mid())
def bands():
    B=[tuple(map(int,r.split())) for r in Path("tmp/shell_bands.txt").read_text(encoding='ascii').splitlines()]
    need(sum(k for i,j,k in B)==11553 and min(i for i,j,k in B)>53000)
    return B
# Laplace polynomials. P has ascending powers of X=exp(-.15(E-8.65)).
W=[a(s) for s in ('0.00156599','-0.10184139154171662','2.1693767677903133','-17.47859016701857',
     '68.22644414912494','-141.14798981397536','153.8616731985293','-74.7554741266527',
     '0','10.521660068487815','0','-1.2015244834197445','0','0','0','0.011094455125400464')]
P=arb_poly(W)
def f(E):
    u=a('8.65')-E
    return exp(a('1.25')*u)*shifted(P,exp(a('.15')*u))
c,d=a('3.15'),a('.25')
r,s,v=[exp(-d*a(t)) for t in ['5.47','6.42','5.14']]
G=exp(c*a('5.14'))/(v-r)**2/(v-s)**2
def gaptest(E):
    x=exp(-d*E)
    return G*exp(-c*E)*(x-r)**2*(x-s)**2
def tail(t):
    u=arb(0)
    for start in [1,2]:
        b=[1]+[0]*80
        for k in range(start,81,2):
            for _ in range(2):
                for j in range(80,k-1,-1):
                    b[j]+=b[j-k]
        u+=sum(b[j]*exp(-t*(a('.93')*j/2-a('2.51'))) for j in range(32,81,2))
    return u+2*exp(1/a('.2').sinh()+t*a('2.51')-40*(a('.93')*t-a('.4')))
def sharper_B():
    q=arb_poly([a(y) for y in ('0.00457594613','0.18000807823','1.06802880596','3.64111604247',
        '9.087963801','18.35548216471','31.76239972716','48.85100941528','68.54795010466',
        '89.36940784048','109.69870168323','127.93610973073','142.54292175845','152.3174212061',
        '156.57697287929','155.12758078617','148.02985073508','135.41132885186','117.67491312722',
        '95.99120513398','72.30502824274','49.12615307413','29.05756524564','14.11342413245',
        '5.03892418914','1')])
    b=exp(-a('8.91')/20)
    roots=[a(x) for x in ['.123230','.290286','.451513','.568124']]
    z=arb_poly([0,1])
    q0=q*z**2*(z-b)
    for x in roots:q0*=(z-x)**2
    need(q0.degree()==36)
    l,h=exp(-a('5.34')/20),exp(-a('5.31')/20)
    Q=q0*(z-l)**2
    Q1=-2*q0*(z-l)
    def norm(p):return sum(abs(x) for x in p.coeffs())
    err=a('3.81e-12')*(norm(Q)+(h-l)*norm(Q1)+(h-l)**2*norm(q0))
    X=exp(-a('8.65')/20)
    D=a('.052')**2*X**2*(X-b)*q(X)*(l-exp(-a('8.61')/20))**2
    for x in roots:D*=(X-x)**2
    J=a('.004954')-a('.138')**2/a('5.35')-a('.052')**2/a('8.65')
    top=arb(0)
    for j in range(10540,100000,3):
        Z=a(j)/1000
        x=exp(-Z/20)
        y=exp(-(Z+a('.003'))/20)
        V=Z*x*x*(b-y)*q(x)*(h-y)**2
        for r0 in roots:V*=((x-r0)**2).max((y-r0)**2)
        top=top.max(V)
    extra=100*exp(-10)*b*q(exp(-5))*h**2
    for x in roots:extra*=x*x
    top=top.max(extra)
    print('B test: cost / signal',(err+J*top)/D,'error',err,'spectral cost',J*top,'signal',D,flush=True)
    need(err+J*top<a('.90')*D)

def first():
    B=bands()
    for tm,bd in [('1.25','5.8'),('3.15','2.68'),('4','2.22')]:
        t=a(tm)
        Z=(sum(k*exp(-t*a(i)/10000) for i,j,k in B)+tail(t))*exp(t*a('5.25'))
        print('scaled heat bound',tm,Z,flush=True)
        need(Z<a(bd))
    # Snap the small bands to cells of width 0.0001.
    U=arb(0); V=arb(0)
    for i,j,k in B:
        if not j:
            need(i>=120000)
            U+=k*(a('2e-6') if i>=139900 else a('6.2e-6'))
            V+=k*G*r**2*s**2*exp(-c*a(i)/10000)
        else:
            m=n=arb(0)
            for z in range(i,j):
                E=rng(z,z+1)/10000
                m=m.max(f(E));n=n.max(gaptest(E))
            U+=k*m;V+=k*n
    U+=a('.000157')*tail(a('1.25'))*exp(a('1.25')*a('10.5'))
    V+=G*r**2*s**2*tail(c)
    print('initial traces f,g <',U.upper(),V.upper(),flush=True)
    need(U<a('10.22') and V<a('.17'))



def gap():
    l1=G*(1+r)**2*(1+s)**2
    m0=gaptest(0)
    minus=(l1-m0)/2
    mp=m0*(c+2*d/(1-r)+2*d/(1-s))
    eta=a('1.77e-7')
    need(a('2.68')*exp(-c*a('5.25'))+a('2e-14')<eta)
    # First doubling: keep the cancellation of the vacuum term proportional to t.
    delta=a('7.2e-15')
    first=(delta*mp+l1*(5*delta*(exp(2*eta)-1)+a('1e-26'))+
           2*minus*a('7e-15')*exp(2*eta))/2
    tailerror=l1*a('1e-24')
    D=G*r**2*s**2*exp(-c*a('10.5'))
    loss=D*a('2.681')**2*exp(8*eta)*7/2
    print('g error',first,tailerror,'pair loss',loss,flush=True)
    need(first<a('.049') and loss<a('.0015') and tailerror<a('1e-10'))
    need(a('.17')+first+tailerror+loss<a('.222'))
    need(gaptest(a('5.08'))>8*a('.222'))
    # 40-time control on L=8w, low spectrum and high remainder
    need(c+2*d*(1/(1-exp(-d*a('.17')))+1/(1-exp(-d*a('1.12')))) < 40)
    R=8*a('.222')/gaptest(a('5.08'))+8*a('2.23')*exp(40*a('5.08')-36*a('5.30')-4*a('5.25'))
    print('scaled R_8w(40)-1 <',R,flush=True)
    need(R<1 and a('5.08')-a(5).log()/40>a('5.03'))

def cutoff(E,p):
    return exp(-a('.141')*(E-a('5.03'))).beta_lower(3*p,3*p+1,regularized=True)

def majorants():
    # positivity, monotonicity on the required B band, early and late pair majorants
    t=a('1.25')
    lim=a('10.5')
    H16=a('.000324')
    for i in range(0,1731):
        u=rng(i,i+1)/1000
        need(shifted(P,u)>0)
    need(exp(a('.15')*(a('8.65')-a('5.03')))<a('1.73'))
    for i in range(7700,27000):
        E=rng(i,i+1)/1000
        u=exp(a('.15')*(a('8.65')-E))
        F=f(E)
        if i<9900:
            need(t*shifted(P,u)+a('.15')*u*shifted(P.derivative(),u)>0)
        if i<10060:continue
        if i<12000:
            need(F*exp(4*(E-lim))<a('.00117'))
        else:
            need(F*exp(t*(E-lim))<a('.000157'))
            need(F<a('6.2e-6'))
            if i>=13990:need(F<a('2e-6'))
        need(F*exp(4*(E-lim))*cutoff(a(i)/1000,16)<H16)
    for i in range(66):
        need(shifted(P,rng(i,i+1)/1000)*exp(t*(a('8.65')-lim))<a('.000157'))
    need(exp(a('.15')*(a('8.65')-27))<a('.066'))
    need(a('.000157')*exp(-t*(27-lim))<a('2e-6'))
    need(48*a('.141')>4-t)
    need(a('.000157')*exp((4-t)*(27-lim))*2**96*exp(-48*a('.141')*(27-a('5.03')))<H16)
    print('f positive; monotonicity and all majorants verified',flush=True)

def trace():
    t=[a('1.25')+a('.15')*j for j in range(len(W))]
    coef=[abs(w)*exp(y*a('8.65')) for w,y in zip(W,t)]
    l1=sum(coef)
    need(l1<a('3.7e11'))
    eta=a('.0082')
    eta4=a('1.69e-9')
    need(a('5.8')*exp(-a('1.25')*a('5.25'))+a('2e-14')<eta)
    need(a('2.22')*exp(-4*a('5.25'))+a('2e-14')<eta4)
    err=a(0)
    for j,v in enumerate(coef):
        if W[j]>0:err+=v*(exp(t[j]*a('7.2e-15'))-1)
        elif W[j]<0:err+=v*2*a('4e-13' if j==1 else '2e-14' if j==3 else '7e-15')
    err*=exp(2*eta)/2
    # P=2,4,8: LF(L)<=.04 X_P <=1.28e-23. P>=16: binomial expansion.
    need(1+2*exp(a('.141')*a('5.03'))<exp(a('1.63')))
    need(a('3.7e11')*(a('1e-21')+4*exp(-a('1.63')*96)*exp(-a('2.4')*16)/(1-exp(-a('2.4'))))<a('1e-8'))
    print('f axis error',err,flush=True)
    need(err+a('1e-8')<a('.014'))
    early=sum(a(p)/2*(a('.00117')*a('2.23')**2*exp(2*p*eta4)+
        a('.000157')*a('5.81')**2*exp(2*p*eta)) for p in (1,2,4,8))
    x=exp(-a('.141')*a('5.03'))
    need(x<a('.5') and (4*x*(1-x))**3<exp(-a('.00076')))
    b=a(1);tot=a(0)
    for p in [16,32,64,128,256,512,1024,2048]:
        if p>16:b*=cutoff(a('10.06'),p)
        tot+=p*exp(2*p*eta4)*b
    r0=exp(-a('.00075')*4096)
    tot+=b*4096*r0/(1-2*r0)
    late=tot*a('.000324')*a('2.23')**2/2
    print('early/late pair loss',early,late,flush=True)
    need(early+late<a('.135'))
    need(a('10.22')+a('.135')+a('.014')<a('10.37'))



@cache
def choose(n):
    return arb(comb(2*n,n))

def binlow(x,n):
    # Lower bound on Pr(Bin(2n,x)>=n) for x>1/2
    ratio=(1-x)/x
    u=choose(n)*(x*(1-x))**n
    total=arb(0)
    for j in range(n,0,-1):
        r0=ratio*j/(2*n-j+1)
        if u<a("1e-14"):
            total+=u*r0/(1-r0)
            break
        u*=r0
        total+=u
    return 1-total

def sharper_A():
    need(min(i for i,j,k in bands())>=53238)
    c,lo,T,u=map(a,['5.35','5.3238','1.4','.35'])
    y,s=exp(-u*a('5.322')),exp(-u*a('8.33'))
    J=a('.004954')-a('.138')**2/c
    mx=40*exp(-40*T)*y*s
    for i in range(4305,20000):
        x=a(i)/500
        z=exp(-u*(i+1)/500)
        mx=mx.max(x*exp(-T*x)*(y-z)*(s-z))
    cost=J*mx+a('3.81e-12')*(1+y)*(1+s)
    sig=a('.138')**2*exp(-T*c)*(y-exp(-u*lo))*(exp(-u*c)-s)
    print('A test: cost / signal',cost/sig)
    need(cost<a('.57')*sig)

def visibility():
    # Check the lower bound for the squared projection onto masses >=B.
    d=(a('5.34')**2-a('5.322')**2)/(a('8.49')**2-a('5.322')**2)
    need(d<a('.0044') and a('.0044')/a('.9956')<a('.067')**2)
    need(1-a('.9716')**2-a('.1961')**2<a('.01754')<a('.133')**2)
    val=arb(1)
    for i in range(670):
        t,v=a(i)/10000,a(i+1)/10000
        h=(a('.0044')*(1+t*t)-t*t).max(arb(0))
        z=(a('.1961')-a('.9717')*v)**2/(1+v**2)
        val=val.min(z/(z+a('.01754')+h+a('.266')*h.sqrt()))
    print('Visible projection lower bound in hidden-shell test',val)
    need(val>a('.4108'))

def transfer():
    from fractions import Fraction as F
    need(F('8.33')/F('5.34')>F('1.559') and F('8.645')/F('5.322')<F('1.625'))
    for m,r,k in [('1','1.77','.843'),('1.625','1.07','.874')]:
        m,r,k=map(F,[m,r,k])
        for l,b,z in [('2','.35',F(1)),('3.15','1.5',min(r,F('4.725')/F('2.75')))]:
            l,b=F(l),F(b)
            need((l-b*z)**2-m*m-r*r/4+z*z/2>F('.02'))
        need((F('1.625') if m==1 else F(1))**2<k*r*r)
    print('Transfer disk constants passed.')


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
    I=min([score(m,m+4) for m in range(5310*4,5340*4,4)],key=lambda v:float(v))
    J=score(8646*4,8646*4)
    K=score(8910*4,8910*4)
    print('curve lower bounds at A, C and B',I,J,K,flush=True)
    need(I>a('9.396') and J>a('.495') and K>a('.255'))
    need(I+2*J>a('10.37') and I+J+2*K>a('10.37'))
    @cache
    def cost(m):return score(4*m,4*m)
    need(I>a('9.4116') and cost(8330)>a('.9698'))
    need(cost(8490)+K>a('.961'))
    need(J+cost(8680)>a('.961'))
    print('Costs at 8.33, 8.49, 8.68',cost(8330),cost(8490),cost(8680))
    V=arb(2)
    for m in range(8490,8650,10):
        up=min(m+10,8645)
        b=min(8910,isqrt((5*8645**2-3*m*m)//2)+1)
        need(b==8910 or 2*b**2+3*m**2>5*8645**2)
        V=V.min(cost(up)+cost(b))
    print('Hidden plus visible minimal cost',V)
    need(V>a('.9628'))
    need(a('9.4116')+a('.961')>a('10.37'))

if __name__=='__main__':
    sharper_B()
    first()
    gap()
    majorants()
    trace()
    lower()
    sharper_A()
    visibility()
    transfer()
    print('All scalar checks passed.')

