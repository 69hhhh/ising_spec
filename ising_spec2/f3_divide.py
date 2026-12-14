"""Single shell divisibility at unequal external rapidities. Exact symbolic checks."""
import sympy as sp
a,b,x,y=sp.symbols("a b x y")
def hj(n,c,x,y):
    u=c+x
    v=c*u/(1+c*y)
    h,g=2,u
    for i in range(2,n+1):
        h,g=g,sp.factor(u*g-v*h)
    return g
def verify(n):
    m=(n-3)//2
    j=hj(n,a,x,y)
    if sp.cancel(j.subs(y,1/x)-a**n-x**n)!=0:raise ValueError(n)
    p=sp.diff(j,y).subs(y,1/x)
    q=sp.factor((p-p.subs({a:b,x:-x}))/x)
    s=sum(a**(2*i)*b**(2*k)*x**(2*(m-i-k)) for i in range(m+1) for k in range(m-i+1))
    if sp.expand(q-n*x*(a*a-b*b)*s)!=0:raise ValueError(q)
    print('spin',n,'linear quotient',q)
for n in [7,11]:verify(n)
print('All polynomial identities checked.')

