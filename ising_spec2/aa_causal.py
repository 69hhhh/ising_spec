"""Two equal masses in a forward matrix element. Exact computations in Q[u,v]."""
import sympy as sp
u,v,z=sp.symbols("u v z")
def pair(n):
    a=1+u
    b=a/(1+v)
    p,q=2,a
    for j in range(2,n+1):
        p,q=q,sp.factor(a*q-b*p)
    return q
def verify(n,poly):
    h=pair(n)
    e=sp.factor(h+h.subs({u:-u,v:-v})-2)
    den=(1-v*v)**(n//2)
    f=sp.Poly(sp.cancel(e*den),u,v,domain=sp.QQ)
    q,r=f.div(sp.Poly((u*v-1)**2,u,v,domain=sp.QQ))
    if not r.is_zero:raise ValueError(r)
    j=sp.factor((q.as_expr()/den).subs(v,1/u))
    if sp.cancel(j+2*n*u**2*poly.subs(z,u**2)/(u**2-1))!=0:raise ValueError(j)
    print('spin',n,'shell quotient',j)
a=z**2+2*z+3
b=z**4+2*z**3+3*z**2+4*z+5
verify(7,a)
verify(11,b)
for c in (b,sp.cancel(a.subs(z,1/z)*z**2)):
    print('remainder',sp.rem(c,a,z),'gcd',sp.gcd(a,c))
    if sp.gcd(a,c)!=1:raise ValueError(c)


