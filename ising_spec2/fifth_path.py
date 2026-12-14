"""Certificate for the lifted two-variable continuation of the 14 -> 5 vector.
All decisions use Arb / Acb interval arithmetic. Endpoints in decimal are rational.
"""
from flint import arb as A, acb as C, ctx
ctx.prec=192
def require(cond):
    if not cond:
        raise ArithmeticError("failed inequality")
g=A.pi()/30
B=2*(6*g).cos()
D=2*B*(7*g).cos()
m=2*B*(4*g).cos()
e=(8*g).cos()
f=m-e
k=(8*g).sin()
a=A("0.65")
b=A("1.9999")
c=A("2.618")
d=A("2.706")
require(d<1+A("9.11")/A("5.33658") and c<1+B)
require(c>D and b>1)
require((b-e)*(c-f)-a**2>A("0.017"))
require((b-e)*(c-f)-k**2<-A("0.11"))
require((c-e)*(c-f)-k**2>A("0.09"))
require((b-e)*(d-f)-k**2>A("0.004"))
require(m>A('2.956') and m<A('2.957') and k<A('.744'))
print("m, e, f, k",*(x.str(11) for x in [m,e,f,k]))
print("start, old endpoint, first raised, second raised margins",
      *((x-e)*(y-f)-r*r for x,y,r in [(b,c,a),(b,c,k),(c,c,k),(b,d,k)]))
def derivative(s,x,z,t,v,R,h,l,sign):
    coeff=2*(s*6*g).cos()/B**s
    P=h**s+(1-h)**s
    Q=l**s+coeff*(1-l)**s
    Pp=s*(h**(s-1)-(1-h)**(s-1))/(t*t*R)
    Qp=s*(l**(s-1)-coeff*(1-l)**(s-1))*l*(1-l)/(2*v*l-v-1+B*B)
    return (s*(x**(s-1)*P-z**(s-1)*Q)+t*x**(s-1)*Pp-v*z**(s-1)*Qp,
            x**(s+1)*Pp-z**(s+1)*Qp)
for sign in [-1,1]:
    bound=A(1000)
    for i in range(65000,74400):
        r=A(i).union(A(i+1))/100000
        x=C(e,-r)
        z=m-x
        t=e**2+r**2
        v=f**2+r**2
        require(A(".86")<t<A("1.01") and A("5.65")<v<A("5.80"))
        require((1-B)**2<v<(1+B)**2)
        R=C(0,(4/t-1).sqrt())
        h=(1+R)/2
        l=C(v+1-B*B,sign*(((1+B)**2-v)*(v-(1-B)**2)).sqrt())/(2*v)
        dx,dy=derivative(7,x,z,t,v,R,h,l,sign)
        Dx,Dy=derivative(11,x,z,t,v,R,h,l,sign)
        det=dx*Dy-dy*Dx
        bnd=(sign*det.real).lower()
        require(bnd>60)
        if bnd<bound:bound=bnd
    print("branch, lower bound for sign*Re(J)",sign,bound.str(10))
print("PASS: two nondegenerate charts on 9400 intervals each.")

