"""Exact decimal test for the subtracted heat trace. Python-flint ball arithmetic.
Numerical search is not needed to reproduce any of these bounds.
"""
from tilt_gap import *
from functools import lru_cache
ctx.prec=224
configure('virial_f.txt')
e0=a('5.229')
e1=a('10.458')
e2=a('10.5')
s=a('.12')
b0=a('.000305')
d0=a('.046')
b1=a('.0000005')
d1=a('.00273')
b2=a('.0000005')
d2=a('.000285')
b3=a('.00000635')
X=Poly([0,1])
class Gate:
    def __init__(self,j,n):
        prec=ctx.prec
        ctx.prec=3100
        v=[a(u) for u in (root/('data/virial_v%d.txt'%j)).read_text(encoding='ascii').split()]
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
        self.S=sum(L[:32])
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
g1=Gate(1,64)
g2=Gate(2,205)
def verify():
    need(t.z(e0)<a('1.7') and t.z(a('5.2'))<a('1.7'))
    n=t.adaptive(0,'1.70',lambda l,r:bquad(l,r,True)<0 and bquad(l,r)<2000)
    print("positive and bounded",n,flush=True)
    def envelope(l,r):
        v=bquad(t.z(r),t.z(l))*exp(-t.t0*(a(12)-t.s0))
        return v<b0+d0*exp(-a('2.75')*(r-12))
    n=t.adaptive('12.96',35,envelope)
    n0=t.adaptive(0,t.z(35),lambda l,r:bquad(l,r)*exp(-t.t0*(a(12)-t.s0))<b0)
    print("high levels",n,n0,flush=True)
    def pair(l,r):
        v=t.zeta*bquad(t.z(r),t.z(l))
        x=1-exp(-a('.3')*(l-e1))
        q=x*x
        return (v*(1-g1(r))<b1+d1*q and
                v*g1(l)*(1-g2(r))*exp(a('.25')*(r-e2))<b2+d2*q)
    n1=t.adaptive(e1,40,pair)
    def last(l,r):
        v=t.zeta*bquad(t.z(r),t.z(l))
        return v*g1(l)*g2(l)*exp(a('.5')*(r-e2))<b3
    n2=t.adaptive('14.36',40,last)
    # beyond E=40, control g1(z)/z^15; use g2<=1
    m=b0*exp(t.t0*a('1.5'))
    need(m*g1(a(40))*exp(a('.25')*(80-e2))<b2 and m*g1(a(40))*g2(a(40))*exp(a('.5')*(80-e2))<b3)
    z0=exp(-s*(80-e0))
    def far(l,r):
        c=shifted(g1.htail,rng(l,r))*z0**15
        return (m*c*exp(a('.25')*(80-e2))<b2 and m*c*g2(a(40))*exp(a('.5')*(80-e2))<b3)
    n3=t.adaptive(0,z0,far)
    need(15*s>a('.5') and m<d1*(1-exp(-a('.3')*(40-e1)))**2)
    print("pair envelopes",n1,n2,n3,flush=True)
    L=sum(abs(v) for _,_,_,_,v in t.nodes)
    print("logs",*((L*value).log().str(10) for value in (g1.S,g1.L,g1.S*g2.S,g1.L*g2.L)),flush=True)
    need(L<a('3.5e13') and (L*g1.S).log()<170 and (L*g1.L).log()<350 and
         (L*g1.S*g2.S).log()<365 and (L*g1.L*g2.L).log()<1350)
if __name__=='__main__':verify()




