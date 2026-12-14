"""Lower bound from the two-particle phase and four mass curves.
All constants in this file are rounded outwards by ball arithmetic.
"""
from vir8_test import *
from math import isqrt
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
    need(h-a('.005')*943/1000<al and h+a('.005')*835/1000>ah)
    m=min(shifted(p,rng(i,i+1)*a('.005')/1000).lower() for i in range(-943,835))-e
    print('known uncut minus exchange',m.str(15),'err',e.str(7),flush=True)
    return m
@lru_cache(None)
def local(i):
    m=(a(i)+a('.5'))/2
    return (m,)+jets(m,a('.30'),a('1.55'),26)
def at(M):
    # the integer chooses an expansion only; check the radius
    i=int(2*float(M.mid()))
    m,q,e=local(i)
    need(abs(M-m)<a('.30') and e<a('1e-10'))
    return shifted(q,M-m)+rng(-e,e)
def extra():
    return min(at(rng(i,i+1)/1000).lower() for i in range(10679,11840))

def phase(k):
    r=a(1) if k==1 else g
    S=[(j*gamma).sin() for j in ([2,10,12] if k==1 else [6,8,12,14])]
    def M(u):
        return (1+r*r+2*r*u.cosh()).sqrt()
    N=4000
    v=a(0)
    for i in range(2*N):
        u=rng(i,i+1)/N
        m=M(u)*rng(al,ah)
        if m>a('15.91'):break
        x=u.sinh()
        v+=at(m).upper()*u.cosh()*sum(s/(x*x+s*s) for s in S)
    need(al*M(a(i)/N)>a('15.9'))
    v*=k/(A.pi()*N)
    print('phase bound',k,i,v.upper().str(12),flush=True)
    return v.upper()

def loss():
    # pointwise angular upper estimate with an interval shifted at its center

    v=A(0)
    for i in range(5229,15750,5):
        j=min(i+5,15750)
        l,r=A(i)/1000,A(j)/1000
        pl=(r*r-l*l).sqrt()
        if i>12840:
            pl=(r*r-a('12.84')**2).sqrt()-(l*l-a('12.84')**2).sqrt()
        z=rng(t.z(r),t.z(l))
        f=exp(t.t0*(t.s0-l))*sum(shifted(P,z).abs_upper() for P in t.polys)
        v+=2*pl*f*(1-g1.milli(j)*g2.milli(j))
    E=a('15.75')
    tail=2*E/(E*E-a('12.84')**2).sqrt()*b0*exp(-t.t0*(E-a('15.3')))/t.t0
    print('loss below, above',v.str(10),tail.str(10),flush=True)
    return v+tail
if __name__=='__main__':
    J=known()
    v=loss()
    A1=phase(1)
    A2=phase(2)
    r=extra()
    print('extra',r.str(12),'total',(J-5*v-A1-A2+r).str(16))
    need(J>a("70489.5333") and v<a(".001") and A1<a("7.60852") and A2<a(".00402") and r>a(".96719"))
    need(J-5*v-A1-A2+r>a("70482.882"))
    need(2*g*(7*gamma).cos()*ah<a("12.84") and (2*g*gamma.cos()-1)*ah<a("11.84"))
    need((1+2*gamma.cos())*al>a("15.92") and (1+g*g+2*g*a("1.1").cosh()).sqrt()*al>a("15.91"))
