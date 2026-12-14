"""Exact checks for the mixed third-leg polynomial and the three-shell alternative."""
import virasoro
import sympy as S
from math import comb
from chiral_variation import matrices,inertia,check
R=S.Rational
X,Y,t=S.symbols("X Y t")
def p(a,b):return a**6-5*b*a**4+6*b**2*a**2-b**3
def h(a,b):return a**5-4*b*a**3+3*b**2*a
def r(z):return z**3-7*z**2+14*z-7
a=Y+1-X
b=Y-1+X
f=p(a,Y)
g=p(b,X*Y)
D=X**2-X*Y-2*X+Y**2-2*Y+1
L=X**2*Y-X**2-X*Y**2-2*X*Y+2*X+Y**3-3*Y**2+3*Y-1
def bernstein(q,x0,x1):
    Q=S.Poly(q.subs(X,x0+t*(x1-x0)),t)
    n=Q.degree()
    return [sum(R(comb(i,j),comb(n,j))*Q.nth(j) for j in range(i+1)) for i in range(n+1)]
def rectangle(q,x0,x1,y0,y1):
    z=S.symbols("z")
    Q=S.Poly(q.subs({X:x0+t*(x1-x0),Y:y0+z*(y1-y0)}),t,z)
    n,m=Q.degree_list()
    return [sum(R(comb(i,k)*comb(j,l),comb(n,k)*comb(m,l))*Q.nth(k,l)
                for k in range(i+1) for l in range(j+1))
                for i in range(n+1) for j in range(m+1)]
def roots():
    x0,x1=R("1.571")**2,R("1.622")**2
    k0,k1=R(".0212816"),R(".0212909")
    points=['.610','.690','.750','.830','.950','1.005','1.540','1.627','1.935','1.994','2.360','2.420']
    for i,v in enumerate(points):
        y=R(v)**2
        sign=(-1)**((i+1)//2)
        z=[sign*c for k in [k0,k1] for c in bernstein((f+k*g).subs(Y,y),x0,x1)]
        print(v,'sign',sign,'smallest signed coefficient',float(min(z)))
        lower=[".048",".022",".009",".098",".120","24"][i//2]
        check(min(z)>R(lower))
    check(R('5.3371')*R('1.627')<R('8.78'))
    y0,y1=R('1.935')**2,R('1.994')**2
    print('Upper root rectangle checks')
    for q,lo in zip([-g,-L,(Y-1)**2-X,Y-(X+2)/2],["885","9","4.8","1.4"]):
        z=rectangle(q,x0,x1,y0,y1)
        print(q,float(min(z)),float(max(z)))
        check(min(z)>R(lo))
    check(S.expand(-g*h(a,Y)+f*(g-X*h(b,X*Y))-r(Y)*Y**3*g
                   -7*Y**3*(X-1)*(Y-1)*(X-(Y-1)**2)*D*L)==0)
    check(S.rem(X**3*f-g*r(X),D,Y)==0)
    print('Shared-direction identities verified.')
def extra():
    G,H=matrices(24)
    val=R('19.156')
    check(val*(R('11.00112')+R(1,24))*R(8,15)<R('10.622')**2)
    signs=inertia(H-val*G)
    print('Level 24 dimension',G.rows,'signs',signs)
    check(signs.count(-1)==3)
if __name__=='__main__':
    roots()
    extra()



