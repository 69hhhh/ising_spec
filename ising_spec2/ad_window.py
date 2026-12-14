"""Two-channel Euclidean margins and endpoint charts for the entire AD interval."""
from flint import arb as A, acb as C, ctx
ctx.prec=192
def require(test):
    if not test: raise ArithmeticError('interval check failed')
g=A.pi()/30
B=2*(6*g).cos()
D=2*B*(7*g).cos()
b,c,d=A('1.9999'),A('2.618'),A('2.753')
require(d<1+A('9.36')/A('5.33617') and D<c<1+B)
require(A('1.4')<D-1 and D+1<A('3.41'))
def compute(m):
    e=(m*m+1-D*D)/(2*m)
    f=m-e
    return e,f,1-e*e
lo=[A(10)]*5
for i in range(14000,34100):
    m=A(i).union(A(i+1))/10000
    e,f,h=compute(m)
    old=(b-e)*(c-f)-h
    hi=(c-e)*(c-f)-h
    hj=(b-e)*(d-f)-h
    require(b>e and c>f and hi>A('.034') and hj>A('.006') and old>-A('.215'))
    vals=[old,hi,hj,A(10),A(10)]
    if i<19000 or i>=31900:
        require(old>A('.026'))
        vals[3]=old
    else:
        require(h>A('.22'))
        vals[4]=h
    for j,v in enumerate(vals):
        if v.lower()<lo[j]:lo[j]=v.lower()
print('old, AA raised, AB raised, old outside, k^2 inside:',*(x.str(9) for x in lo))
require((1-B)**2<D*D-A('.22') and D*D<(1+B)**2)
def row(s,x,z,l):
    v=D**2
    h=C(1,A(3).sqrt())/2
    d=2*(s*6*g).cos()/B**s
    P=h**s+(1-h)**s
    Q=l**s+d*(1-l)**s
    Pp=s*(h**(s-1)-(1-h)**(s-1))/(2*h-1)
    Qp=s*(l**(s-1)-d*(1-l)**(s-1))*l*(1-l)/(2*v*l-v-1+B*B)
    return (s*(x**(s-1)*P-z**(s-1)*Q)+x**(s-1)*Pp-v*z**(s-1)*Qp,
            x**(s+1)*Pp-z**(s+1)*Qp)
for a,j in [(17,3),(13,4),(8,5),(5,6)]:
    x=C((a*g).cos(),-(a*g).sin())
    m=x.real+(D**2-x.imag**2).sqrt()
    for sign in (-1,1):
        l=C((5*g).cos(),sign*(5*g).sin())/D
        dx,dy=row(7,x,m-x,l)
        Dx,Dy=row(11,x,m-x,l)
        det=dx*Dy-dy*Dx
        print('j, sign, m, J, abs(J)',j,sign,m.str(10),det.str(10),abs(det).str(10))
        require(abs(det)>1)
print('PASS 20100 intervals, 8 endpoint determinants.')
