"""Tests for the three-particle bound. Argument a, b, c or d."""
from tilt_gap import *
from functools import lru_cache
from flint import arb_mat
ctx.prec=224
import sys
tag=sys.argv[1] if len(sys.argv)>1 else "a"
ix="abcd".index(tag)
name="by"+tag+("1" if ix==3 else "2")
cut=a(["17.14","17.62","17.88","18.07"][ix])
limit=cut-a(".54")
t.s0,t.x0,t.dt,t.t0=a(9),a('.205'),a('.16'),a('1.03')
t.initialize([l.split() for l in (root/('data/'+name+'_f.txt')).read_text(encoding='ascii').splitlines()])
need(len(t.polys)==8 and all(p.degree()<=15 for p in t.polys))
t.zeta=exp(-t.t0*a('1.5'))
e0,e1,e2=a('5.229'),a('10.458'),a('10.5')
s=a('.12')
b0=a(['.0000081','.00000265','.00000141','.00000024'][ix])
b1=a('.000002')
b2=a('.000002')
d1=a(['.00418','.00228','.00159','.000322'][ix])
d2=a(['.00439','.00276','.00212','.00067'][ix])
b3=a(['.00000175','.00000096','.00000071','.00000069'][ix])
X=Poly([0,1])
class Gate:
    def __init__(self,j,n):
        prec=ctx.prec
        ctx.prec=3100
        v=[a(u) for u in (root/('data/'+name+'_v%d.txt'%j)).read_text(encoding='ascii').split()]
        need(len(v)==n+1)
        # shifted Jacobi P_k^(8,14)(2z-1), integer power-basis coefficients
        J=Poly([0])
        for k,u in enumerate(v):
            # z^l coefficient (-1)^(k-l) binom(k+14,k-l) binom(k+22+l,l)
            J+=u*Poly([(-1)**(k-l)*comb(k+14,k-l)*comb(k+22+l,l) for l in range(k+1)])
        h=(X**14*(1-X)**8*J*J).integral()
        need(h(1)>0)
        self.h=h*(1/h(1))
        self.n=2*n+23
        need(self.h.degree()==self.n and all(self.h[i].is_zero() for i in range(15)))
        L=[abs(c)*exp(a('.12')*a('5.229')*i) for i,c in enumerate(self.h.coeffs())]
        self.L=sum(L)
        self.S=sum(L[:34])
        self.htail=Poly(self.h.coeffs()[15:])
        self.charts={}
        ctx.prec=prec
    def eval(self,z):
        # evaluate at midpoint after expanding around a nearby dyadic rational
        k=int(round(32*float(z)))
        if k not in self.charts:
            prec=ctx.prec
            ctx.prec=3100
            h=self.h(Poly([A(k)/32,1]))
            ctx.prec=prec
            self.charts[k]=Poly([x+0 for x in h.coeffs()])
        return self.charts[k](z-A(k)/32)
    @lru_cache(40000)
    def milli(self,i):
        return self(A(i)/1000)
    def __call__(self,E):
        z=exp(-s*(E-e0))
        return self.eval(z)


g1=Gate(1,62)
g2=Gate(2,205)
def bernstein(n):
    return arb_mat([[A(comb(j,k))/comb(n,k) for k in range(n+1)] for j in range(n+1)])
def trans(l,r):
    x=Poly([l,r-l])
    v=[Poly([1]),x]
    while len(v)<8:v.append(2*x*v[-1]-v[-2])
    return bernstein(7)*arb_mat([[p[j] for p in v] for j in range(8)])
cuts=[trans(A(i)/4,A(i+1)/4).transpose() for i in range(-4,4)]
b15=bernstein(15)
def checkrow(v,L,H):
    if all(L<z<H for z in v):return True
    if v[0]<=L or v[-1]<=L or v[0]>=H or v[-1]>=H:return False
    stack=[(v,0)]
    while stack:
        v,n=stack.pop()
        if all(L<z<H for z in v):continue
        if n>26:return False
        s=[v[0]];d=[v[-1]]
        while len(v)>1:
            v=[(z+y)/2 for z,y in zip(v,v[1:])]
            s.append(v[0]);d.append(v[-1])
        if not L<s[-1]<H:return False
        stack.extend([(s,n+1),(d[::-1],n+1)])
    return True
def bounds(l,r,L,H):
    table=[v(Poly([l,r-l])) for v in t.polys]
    B=b15*arb_mat([[v[j] for v in table] for j in range(16)])
    for C in cuts:
        for row in (B*C).tolist():
            if not checkrow(row,L,H):return False
    return True
def check(l,r,H):
    return bounds(t.z(r),t.z(l),-A(1),H)
def verify():
    print("test",tag,limit,cut)
    L=sum(abs(v) for _,_,_,_,v in t.nodes)
    print("logs",*((L*value).log().str(12) for value in (g1.S,g1.L,g1.S*g2.S,g1.L*g2.L)),flush=True)
    need(L<a("1.03e16"))
    for E in (cut,cut-a(".18")):print("angle",E,(2*exp(-s*(E-e0))-1).acos().str(13))
    Y=(2*exp(-s*(cut-e0))-1).acos()
    Y0=(2*exp(-s*(cut-a(".18")-e0))-1).acos()
    need(Y-Y0>a(".01132") and Y<a("2.18"))
    need(((a("2.18")+a(".06"))/2).cos()**2>exp(a("-1.68")))
    need((1+2*exp(s*e0)).acosh()<a("2.24"))
    first=4*exp(a("1.68")*8)/(35*A.pi()*(a("9.75")*2048*a(".000156"))**35)
    need(first*6000000*exp(a("1.03")*9+s*e0*8)*4/2048<a(".0026"))
    top=a("6000000")
    print("bounded",t.adaptive(0,t.z(a("5.20")),lambda l,r:bounds(l,r,-top,top)),flush=True)
    print("positive",t.adaptive(0,t.z(a("13.87")),lambda l,r:bounds(l,r,A(0),top)),flush=True)
    print("tail",t.adaptive(0,t.z(limit),lambda l,r:bounds(l,r,A(0),b0*exp(t.t0*(limit-9)))),flush=True)
    print("free tail",t.adaptive(0,t.z(a("17.02")),lambda l,r:bounds(l,r,A(0),2*b0*exp(t.t0*(limit-9)))),flush=True)
    def signed(l,r):
        z=rng(t.z(r),t.z(l))
        H=sum(shifted(P,z).abs_upper() for P in t.polys)*exp(t.t0*(9-e0))
        return H*(1-g1(r)*g2(r))<a('.0008')
    print("signed",t.adaptive(e0,"13.87",signed),flush=True)
    def pair(l,r):
        q=(1-exp(-a('.3')*(l-e1)))
        q=q*q
        K=t.zeta*(1-g1(r))
        R=t.zeta*g1(l)*(1-g2(r))*exp(a('.51')*(r-e2))
        H=top
        if K.upper()>0:H=H.min((b1+d1*q)/K.upper())
        if R.upper()>0:H=H.min((b2+d2*q)/R.upper())
        return bounds(t.z(r),t.z(l),-top,H)
    def last(l,r):
        H=b3/(t.zeta*g1(l)*g2(l)*exp(a('.835')*(r-e2)))
        return check(l,r,H)
    print("pairs",t.adaptive(e1,40,pair),flush=True)
    print("last",t.adaptive(cut-a('.18'),40,last),flush=True)
    m=b0*exp(t.t0*(limit-e2))
    print("m",m.str(11))
    # The first gate needs the sharper coefficient maximum near infinity.
    v=(b1+d1*(1-exp(-a('.3')*(40-e1)))**2)/t.zeta
    print("first tail",t.adaptive(0,t.z(a(40)),lambda l,r:bounds(l,r,A(0),v)),flush=True)
    def mid(l,r):
        z=m*g1(l)
        return z*exp(a('.51')*(r-e2))<d2/2 and z*g2(l)*exp(a('.835')*(r-e2))<b3
    print("mid tail",t.adaptive(40,80,mid),flush=True)
    z0=exp(-s*(80-e0))
    def far(l,r):
        c=shifted(g1.htail,rng(l,r)).abs_upper()*z0**15
        return m*c*exp(a('.51')*(80-e2))<d2/2 and m*c*g2(a(80))*exp(a('.835')*(80-e2))<b3
    print("far",t.adaptive(0,z0,far))
if __name__=="__main__":verify()




