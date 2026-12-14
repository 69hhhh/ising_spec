"""Lower bound from the two-particle phase and four mass curves.
All constants in this file are rounded outwards by ball arithmetic.
"""
from by_test import *
gamma=A.pi()/30
g=2*(6*gamma).cos()
al=a('5.32729')
ah=a('5.33617')
def jets(m,r,R,n):
    # Taylor coefficients of the unrestricted J, including a disk remainder
    need(m>R and R>r)
    M=a(0);cs=[a(0)]*(n+1)
    for j,k,y,x,c in t.nodes:
        D=(y*y+x*x).sqrt()
        M+=abs(c)*2*y*(m+R)/D*(D*(m-R)).bessel_k(1)
        d=[2*y*m/D*(m*D).bessel_k(1),-2*y*m*(m*D).bessel_k(0)]
        for i in range(n-1):
            d.append(((1-i)*(i+1)*d[i+1]+D*D*(m*d[i]+(d[i-1] if i else 0)))/(m*(i+2)*(i+1)))
        cs=[b+c*v for b,v in zip(cs,d)]
    return Poly(cs),M*(r/R)**(n+1)/(1-r/R)
def known():
    h=a('5.332')
    need(al>h-a('.005') and ah<h+a('.005'))
    p=Poly([0]);e=a(0)
    for r,w in [(a(1),1),(g,1),(2*gamma.cos(),1),(2*g*(7*gamma).cos(),1),(a(2),a('-.25'))]:
        q,err=jets(h*r,a('.005')*r,a('.5')*r,16)
        p+=w*q(X*r)
        e+=abs(w)*err
    return p,e
@lru_cache(None)
def local(i):
    m=(a(i)+a('.5'))/2
    return (m,)+jets(m,a('.30'),a('1.55'),30)
def at(M):
    # the integer chooses an expansion only; check the radius
    i=int(2*float(M.mid()))
    m,q,e=local(i)
    need(abs(M-m)<a('.30') and e<a('1e-10'))
    return shifted(q,M-m)+rng(-e,e)
def loss():
    v=A(0);r0=a("13.87")
    j0=int(round(float(cut)*1000))-180
    for i in range(5229,j0,5):
        j=min(i+5,j0)
        l,r=A(i)/1000,A(j)/1000
        pl=(r*r-l*l).sqrt()
        if l>r0:pl=(r*r-r0*r0).sqrt()-(l*l-r0*r0).sqrt()
        z=rng(t.z(r),t.z(l))
        f=exp(t.t0*(t.s0-l))*sum(shifted(P,z).abs_upper() for P in t.polys)
        v+=2*pl*f*(1-g1.milli(j)*g2.milli(j))
    E=A(j0)/1000
    tail=2*E/(E*E-r0*r0).sqrt()*b0*exp(-t.t0*(E-limit))/t.t0
    print('loss below, above',v.str(10),tail.str(10),flush=True)
    return (v+tail).upper()
h=a("5.332")
R=a(".005")
def phase(k,ell):
    T=[(1,1,1,[2,10,12]),(2,1,g,[6,8,12,14]),(2,1,2*gamma.cos(),[1,3,9,11,11,13]),(1,g,g,[2,6,8,10,12,12,14])]
    n,r,t0,ss=T[k]
    S=[(j*gamma).sin() for j in ss]
    N=6000 if k==0 else 1000
    v=[A(0) for _ in range(5)]
    e=A(0);W=A(0)
    for i in range(3*N):
        u=rng(i,i+1)/N
        r1=(r*r+t0*t0+2*r*t0*u.cosh()).sqrt()
        if r1*al>cut:break
        x=u.sinh()
        w=u.cosh()*sum(s/(x*x+s*s) for s in S)
        m0,q,err=local(int(2*float((h*r1).mid())))
        z=h*r1-m0
        need(abs(z)+R*r1<a('.30') and err<a('1e-11'))
        # interval substitution, x is the actual mass offset
        cs=q(Poly([z,r1])).coeffs()
        for j in range(5):
            v[j]+=w*cs[j]
        e+=w*(err+R**5*sum(abs(t1)*R**j for j,t1 in enumerate(cs[5:])))
        if r1*al<a("13.87"):W+=w
    need(i<3*N-1)
    f=n/(A.pi()*N)
    print("phase",k,i,(v[0]*f).str(13),(f*W*ell).str(9),flush=True)
    return Poly(v)*f,((e+W*ell)*f).upper()
def extra(ell):
    low=min(at(rng(i,i+1)/1000).lower() for i in range(10654,13870))
    need(low>ell)
    print("min on [10.654,13.87]",low.str(9),flush=True)
    end=[12310,12570,12750,12905][ix]
    m=min(at(rng(i,i+1)/1000).lower() for i in range(11840,end))-ell
    print("extra through",end,"minimum",m.str(15),flush=True)
    return m
if __name__=="__main__":
    v=loss()
    T=extra(v)
    p,e=known()
    e+=5*v
    if ix>=1:
        j=at(2*g*rng(al,ah))
        print("BB exchange",(j/4).str(9))
        e+=j.upper()/4
    for i in range(3+(ix>=1)):
        q,b=phase(i,v)
        p-=q
        e+=b
    u0=min(shifted(p,rng(i,i+1)*R/1000).lower() for i in range(-943,836))-e
    print("baseline and lower",u0.str(17),(u0+T).str(17),"err",e.str(10),flush=True)
    need(u0>a(["1826775.037","1534938.281","1460430.099","1539036.272"][ix]))
    need(T>a(["3.243","1.903","1.353",".974"][ix]))
    need(ah*2*g*(7*gamma).cos()<a("12.84") and al*2*g*(7*gamma).cos()>a("12.8"))
    need(al*(1+g)>a("13.87") and al*2*g>a("17.16"))
    need(2*g*al*a(".31").cosh()>a("18.07"))
    need(ah*(g+2*g*gamma.cos())/2<a("12.905"))
