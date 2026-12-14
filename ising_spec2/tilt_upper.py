"""Full dyadic-cylinder curve budget through 9.36.
Strict arithmetic only. Uses the energy bands and small-cylinder inputs from twist.tex.
"""
from tilt_gap import *
from functools import lru_cache
from shell_bounds import binlow
ctx.prec=352
lo=a('5.229')
dt=a('.17')
q=a('.137')
b=a('.000104');d=a('.0096')
X=Poly([0,1])
def step():
    v=[a(x) for x in (root/'data/tilt_step.txt').read_text().split()]
    need(len(v)==23)
    f=Poly([0])
    for n,w in enumerate(v):
        f+=w*sum(comb(n+7,k)*comb(n+12,n-k)*(X-1)**(n-k)*X**k for k in range(n+1))
    p=(X**12*(1-X)**7*f*f).integral()
    need(p(1)>0)
    return p*(1/p(1))
K=step()
def gate(E):
    return K(exp(-dt*(E-lo)))
def H(E,P):
    return exp(-q*(E-lo)).beta_lower(3*P,3*P+1,regularized=True)
def changes():
    # K inserted at P=8 and retained. Binomial gates start at P=32.
    costs=cost1()
    n=sum(abs(v) for j,k,y,x,v in t.nodes)
    ck=sum(abs(c)*exp(i*dt*lo) for i,c in enumerate(K.coeffs()))
    short=sum(abs(c)*exp(i*dt*lo) for i,c in enumerate(K.coeffs()) if a('1.25')+i*dt<5)
    print('logs step, full, short',ck.log().str(10),(ck*n).log().str(10),(short*n).log().str(10),flush=True)
    need((ck*n).log()<173 and (short*n).log()<115 and K.degree()==64)
    # P>=8, t>=3.46. D>=5: S_D(a)-1 <= exp(-23 P)
    # D<5: S_D(w)-1 <=exp(-16), a/w>=.97 P
    need(a('2.181')*exp(-a('5.25')*4)<a('1.7e-9'))
    for P in [8,16]:
        costs+=4*(ck*n*exp(-a('22.8')*P)+short*n*exp(-a('15.4')*P))
    need((1+2*exp(q*lo)).log()<a('1.63'))
    costs+=4*exp(173-a('1.63')*192-a('3.24')*32)/(1-exp(-a('3.24')*32))
    print('exchange',costs.str(9))
    return costs
def pairs():
    E0=2*lo
    def base(l,r):
        return t.zeta*bquad(t.z(r),t.z(l))
    def test(l,r):
        m=base(l,r)
        x=exp(a('2.75')*(r-a('10.5')))
        if not m<b+d/x:return False
        value=m*gate(l)
        return value<a('.00000055')+a('.00022')/x and value*H(l,32)*x<a('.000079')
    n=t.adaptive(E0,25,test)
    n1=t.adaptive(0,t.z(25),lambda l,r:t.zeta*bquad(l,r)<b)
    need(b*gate(a(25))<a('.00000055'))
    need(96*q>a('2.75') and b*2**192*exp(a('2.75')*a('14.5')-96*q*(25-lo))<a('.000079'))
    print('pairs, intervals',n,n1,flush=True)
    total=a(0);pdt=a(1)
    for p in [32,64,128,256,512,1024,2048]:
        if p>32:pdt*=H(E0,p)
        total+=p*exp(a('3.4e-9')*p)*pdt
    z=exp(-q*(E0-lo))
    need(z<a('.5') and (4*z*(1-z))**3<exp(-a('.0015')))
    rr=exp(-a('.00149')*4096)
    total+=pdt*4096*rr/(1-2*rr)
    parts=[early(b,d,[1,2,4]),early(a('.00000055'),a('.00022'),[8,16]),
           total*a('.000079')*a('2.181')**2/2]
    print('pairs',*(v.str(9) for v in parts),flush=True)
    return sum(parts)
def upper():
    configure('tilt_upper.txt')
    need(t.z(lo)<a('1.73'))
    n=t.adaptive(0,'1.73',lambda l,r:bquad(l,r,True)<0)
    print('positivity',n,flush=True)
    t.b=b;t.d=d
    U=t.excite()+pairs()+changes()
    print('U',U.str(13),flush=True)
    return U




def joint():
    # J(A)+J(B) as one function of A.
    m0=a('5.332');rad=a('.005');R=a('.5')
    u=(1+A(5).sqrt())/2
    n=16
    cs=[a(0)]*(n+1);mx=a(0)
    for j,k,y,x,c in t.nodes:
        D=(y*y+x*x).sqrt()
        for r in (a(1),u):
            m=m0*r
            mx+=abs(c)*2*y*(m+R*r)/D*(D*(m-R*r)).bessel_k(1)
            d=[2*y*m/D*(m*D).bessel_k(1),-2*y*m*(m*D).bessel_k(0)]
            for i in range(n-1):
                d.append(((1-i)*(i+1)*d[i+1]+D*D*(m*d[i]+(d[i-1] if i else 0)))/(m*(i+2)*(i+1)))
            cs=[b0+c*v*r**j0 for j0,(b0,v) in enumerate(zip(cs,d))]
    err=mx*(rad/R)**(n+1)/(1-rad/R)
    g=Poly(cs)
    value=min(shifted(g,rng(i,i+1)*rad/1000).lower() for i in range(-1000,1000))-err
    print("joint uncut",value.str(14),'err',err.str(9),flush=True)
    return value
@lru_cache(None)
def lower_cut(i):
    if i>10200:return a(0)
    E=A(i)/1000
    x=exp(-q*(E-lo))
    need(x>a('.5') and x<1)
    z=(4*x*(1-x))**96
    v=gate(E)
    for j in range(5,19):
        if z<a('1e-19'):break
        # the elementary lower bound does not require evaluating a large Beta function
        if j<11:v*=binlow(x,3*2**j)
        else:v*=1-z
        z=z*z
    need(z<a('1e-10'))
    return (v*(1-z/(1-z))).lower()
def loss(m0,m1):
    ml=a(m0)/1000;mh=a(m1)/1000
    val=a(0)
    for i in range(m0,15400):
        e1=A(i)/1000;e2=A(i+1)/1000
        l=(e1*e1-mh*mh).max(0).sqrt() if i>m1 else a(0)
        r=(e2*e2-ml*ml).sqrt()
        width=r if i<m1 else (e2*e2-mh*mh).sqrt()-l
        val+=2*width*t.F(rng(e1,e2),rng(l,r)).upper()*(1-lower_cut(i+1))
    E=a('15.4')
    val+=2*E/(E*E-mh*mh).sqrt()*(b*exp(-a('1.25')*(E-a('10.5')))/a('1.25')+d*exp(-4*(E-a('10.5')))/4)
    print('loss',m0,m1,val.str(10),flush=True)
    return val
def test():
    u=upper()
    j=joint()
    v=loss(5327,5337)
    w=loss(8619,8635)
    print('balance', (j-u-w-v).str(10),flush=True)
    t.infcut=lower_cut
    r=t.curve(9110,9360,dm=5,dp=4)
    print('difference',(j-u-w-v+r).str(10))
    need(a('5.32729')*(1+A(5).sqrt())/2>a('8.619'))
    need(a('5.33617')*(1+A(5).sqrt())/2<a('8.635'))
    need(u<a('3304.388') and j>a('3303.591') and v<a('.0064') and w<a('.095') and r>a('.987'))
    need(j-u-w-v+r>a('.09') and a('1.753')*a('5.33617')<a('9.36'))
    print("PASS: no third cylinder curve through 9.36")

if __name__=='__main__':test()

