"""Arb estimates for twist.tex. Run gap_cylinder.py, twist_cylinder.py first."""
from shell_bounds import (a,exp,arb,arb_poly,need,Path,isqrt,cache,tail,binlow,
                          rng,shifted,cutoff,bands)

FB = [
  ['0.000249040219886','-0.013012870385671','0.445068646019615','-5.497506196372967','33.083049112974642','-108.884272885753390','203.470602097807841','-208.864702186156023','97.567298094747883','0','-11.817109012500968','0','0','0.590416952250151','0','0'],
  ['0.000198114376489','-0.028340612486449','0.704266266488040','-6.973430024721964','35.287503362513455','-100.844020439053381','166.871371378721221','-152.721988990732569','63.080301313342268','0','-5.265766632905935','0','0','0','0','0'],
  ['-0.000049925901904','0.005753448537453','-0.097513800129065','0.561286506785742','-1.403803692883421','1.371975898131656','0.228033190662831','-1.035271786922174','0','0.400751410194916','0','0','0','0','0','-0.000504841631073'],
]
FC = [
  ['0.000097635949855','0.105576400723845','-2.507054761865748','22.406273783460623','-97.208878438125154','224.121940045700057','-272.092256776187128','145.701189920459825','0','-21.394231437596247','0','0','1.262951181915077','0','0','0'],
  ['-0.000000000018081','0.006514969056057','-0.297522595146808','3.780550282115323','-20.194464350762900','51.619498830004076','-61.873882005696132','25.304634822501285','5.139728808293949','0','-2.938247946257677','0','0','0','0','0'],
  ['-0.000096636254992','0.004370166837026','-0.052534475201676','0.272443719720868','-0.776398331939308','1.343490779393209','-1.163291280690332','0','0.339227288856252','0.189806299168456','0','0','0','-0.000313417872262','-0.000617498698250','0'],
]

t0,dt,s0,x0=a('1.25'),a('.15'),a('8.65'),a('.4')
zeta=exp(-t0*a('1.85'))
Epair=a('10.06')
Ecut=a('10.575')
def z(E):return exp(dt*(s0-E))
def qmax(A,B,C):
    # Enclose the maximum for all three interval coefficients, |cos|<=1.
    u=A+B.abs_upper()+C
    if C<0:
        if B.abs_lower()>-4*C:return u
        if B.abs_upper()<-5*C:return A-C-B*B/(8*C)
    if C>=0:return u
    return A+B.abs_upper()+C.abs_upper()
def adaptive(l,h,test):
    n=0
    todo=[(a(l),a(h))]
    while todo:
        l,h=todo.pop()
        if test(l,h):
            n+=1
        else:
            if h-l<a('1e-10'):
                print("Failed at",l,h,flush=True)
                raise ArithmeticError()
            mid=(l+h)/2
            todo.extend([(l,mid),(mid,h)])
    return n
def initialize(W):
    global polys,nodes,y,b,d,h
    params=(['.000045','.0000405','.000089','.000049'] if W is FB else
            ['.00150','.000159','.00203','.00099'])
    y,b,d,h=map(a,params)
    polys=[arb_poly(list(map(a,row))) for row in W]
    nodes=[(j,k,t0+dt*j,x0*k,a(v)*exp(s0*(t0+dt*j))) for k,row in enumerate(W)
           for j,v in enumerate(row) if v!='0']
def rows(Z):
    return [shifted(row,Z) for row in polys]
def check():
    def mx(l,r):
        return zeta*qmax(*rows(rng(l,r)))
    need(z(a('5.03'))<a('1.73'))
    n=adaptive(0,'1.73',lambda l,r:qmax(*[-c for c in rows(rng(l,r))])<0)
    n1=adaptive(0,z(Ecut),lambda l,r:mx(l,r)<y)
    n2=adaptive(0,z(25),lambda l,r:mx(l,r)<b)
    def pairs(l,r):
        bound=mx(z(r),z(l))
        x=exp(a('2.75')*(r-a('10.5')))
        return bound<b+d/x and bound*x*cutoff(l,16)<h
    n3=adaptive(Epair,25,pairs)
    need(48*a('.141')>a('2.75') and y*exp(a('2.75')*a('14.5'))*2**96*exp(-48*a('.141')*(25-a('5.03')))<h)
    print("positivity, heat and pair bounds:",n,n1,n2,n3,flush=True)
def excite():
    V=[list(map(int,l.split())) for l in Path('tmp/gap_bands.txt').read_text().splitlines()]
    need(len(V)==len(bands()) and min(u for u,v,k in V[17:])>=105750)
    mb=[0,1,2,3,4,5,6,0,1,7,2,3,4,8,5,9,6]
    U=arb(0)
    def D(q):
        return -t0*q-dt*arb_poly([0,1])*q.derivative()
    for p,(l,r,k) in zip(mb,V):
        need(k==1+int(p!=0))
        q=sum((x0*p*j).cos()*row for j,row in enumerate(polys))
        dq=D(q)
        ddq=D(dq)
        mx=arb(0)
        for j in range(l,r):
            E=rng(j,j+1)/10000
            e=E.mid()
            m=exp(t0*(s0-e))*(q(z(e))+(E-e)*dq(z(e)))
            m+=exp(t0*(s0-E))*(E-e)*(E-e)*shifted(ddq,z(E))/2
            mx=mx.max(m)
        U+=k*mx
    high=sum(weight*(sum(k*exp(-t*(a(u)/10000-a('10.5'))) for u,v,k in V[17:])+tail(t)*exp(t*a('10.5'))) for weight,t in ((b,t0),(d,a(4))))
    print('Initial, high part',U.upper(),high,flush=True)
    return U.upper()+high
def doubling():
    sm=[[a(v)/10**22 for v in l.split()] for l in Path("tmp/twist_small.txt").read_text().splitlines()]
    need(len(sm)==16 and all(len(row)==3 and max(row)<a('1.1e-11') for row in sm))
    eta=a('.0082')
    change=exp(2*eta)*sum(abs(v)*(exp(t*a('7.2e-15'))-1+a('2.001')*sm[j][k]) for j,k,t,x,v in nodes)/2
    L=sum(abs(v) for j,k,t,x,v in nodes)
    print('coefficient norm, first change:',L,change,flush=True)
    need(L<a('2e12'))
    cost=a(0)
    for p in [2,4,8]:
        cost+=L*exp(2*p*eta)*(exp(7*a('.008')*a('4e-11')**p)-1+a('2.001')*a('1.1e-11')**p)/(2*p)
    need(cost+5*L*exp(-a('1.63')*96-a('2.4')*16)/(1-exp(-a('2.4')))<a('1e-8'))
    early=sum(a(p)/2*(b*a('5.72')**2*exp(a('.0164')*p)+d*a('2.181')**2*exp(a('3.4e-9')*p)) for p in (1,2,4,8))
    B=a(1);tot=a(0)
    for p in [16,32,64,128,256,512,1024,2048]:
        if p>16:B*=cutoff(Epair,p)
        tot+=p*exp(a('3.4e-9')*p)*B
    r0=exp(-a('.00075')*4096)
    tot+=B*4096*r0/(1-2*r0)
    late=tot*h*a('2.181')**2/2
    print('pair contributions',early,late,flush=True)
    return early+late+change+a('1e-8')




@cache
def infcut(i):
    if i>9800:return arb(0)
    E=a(i)/1000
    x=exp(-a('.141')*(E-a('5.03')))
    need(x>a('.5') and x<1)
    q=(4*x*(1-x))**48
    r=arb(1)
    for j in range(4,14):
        if q<a('1e-15'):break
        r*=binlow(x,3*2**j)
        q=q*q
    need(q<a('.001'))
    return (r*(1-q/(1-q))).lower()
def F(E,p):
    u,v,r=rows(z(E))
    c=(x0*p).cos()
    return exp(t0*(s0-E))*(u+v*c+r*(2*c*c-1))
def full(m0,r0):
    # All Taylor coefficients are summed before interval evaluation.
    n=14; R=a('.5')
    cs=[arb(0)]*(n+1)
    M=arb(0)
    for j,k,t,x,v in nodes:
        D=(t*t+x*x).sqrt()
        M+=abs(v)*2*t*(m0+R)/D*(D*(m0-R)).bessel_k(1)
        c=[2*t*m0/D*(m0*D).bessel_k(1),-2*t*m0*(m0*D).bessel_k(0)]
        for i in range(n-1):
            c.append(((1-i)*(i+1)*c[i+1]+D*D*(m0*c[i]+(c[i-1] if i else 0)))/(m0*(i+2)*(i+1)))
        cs=[u+v*w for u,w in zip(cs,c)]
    err=M*(r0/R)**(n+1)/(1-r0/R)
    print("Cauchy bound and error",M,err,flush=True)
    p=arb_poly(cs)
    return min(shifted(p,rng(i,i+1)*r0/100).lower() for i in range(-100,100))-err
def firstcurve():
    l,r=5327,5337
    lo,hi=a(l)/1000,a(r)/1000
    J=full((hi+lo)/2,(hi-lo)/2)
    tailA=arb(0)
    for i in range(l,10575,2):
        j=i+2
        E1,E2=a(i)/1000,a(j)/1000
        pl=arb(0) if i<=r else (E1*E1-hi*hi).sqrt()
        pr=(E2*E2-lo*lo).sqrt()
        delta=pr if i<r else (E2*E2-hi*hi).sqrt()-pl
        cost=1-infcut(j)
        tailA+=2*delta*F(rng(E1,E2),rng(pl,pr)).upper()*cost
    need(2*Ecut/(Ecut**2-hi**2).sqrt()/t0<a('3.2'))
    tailA+=a('3.2')*y
    print("first uncut and loss",J,tailA,flush=True)
    return J-tailA
def curve(l,r,dm=5,dp=3):
    mn=a(1e4)
    for i in range(l,r,dm):
        j=min(i+dm,r)
        total=a(0)
        for p in range(0,6000,dp):
            edge=isqrt(j*j+(p+dp)**2)+1
            if edge>9800:break
            E=rng(i*i+p*p,j*j+(p+dp)**2).sqrt()/1000
            val=F(E,rng(p,p+dp)/1000).lower().max(a(0))
            total+=val*infcut(edge)
        mn=mn.min(2*dp*total/1000)
    print('lower integral',l,r,mn,flush=True)
    return mn


def main():
    for W in [FB,FC]:
        name='B' if W is FB else 'C'
        print('Filter',name,flush=True)
        initialize(W)
        check()
        U=excite()+doubling()
        A=firstcurve()
        print('Upper total, lower at A',U,A,flush=True)
        if W is FB:
            B=curve(8385,8583)
            need(U<a('889.5391') and A>a('888.6526') and B>a('.891'))
            need(a('888.6526')+a('.891')>a('889.5391'))
        else:
            B=curve(8583,8638)
            C=curve(8780,9110)
            need(U<a('1722.837') and A>a('1718.221') and B>a('3.839') and C>a('.796'))
            need(a('1718.221')+a('3.839')+a('.796')>a('1722.837'))
    print('All trace comparisons passed.',flush=True)
if __name__=='__main__':main()


