"""Checks for the two orderings at BB -> G.  Arithmetic in F_61 or the cyclotomic field."""
import sympy as s
from ward_pairs import r,mod,z,C,check,val,arb
M,v,e=s.symbols("M v e")
p=61
def L(j):return pow(2,j,p)
def c(j):return (L(6*j)+L(-6*j))%p
B=c(1)
def l(j,h):return c(j)*(L(h*j)+L(-h*j))%p
def red(t):return s.Poly(t,v,modulus=p).as_expr()
def pair(h):
    m=l(1,h);out=[]
    for Y in (lambda j:1,c,lambda j:(L(j)+L(-j))%p):
        a=m*v*v-(m*m+1-Y(1)**2)*v+m
        b=Y(1)**7*(v**7-l(7,h))+Y(7)*(m-v)**7
        out.append(int(s.resultant(a,b,v))%p)
    print('pair',h,m,out)
    check(out==([15,12,26] if h==1 else [14,29,59]))
def pow3(m,u):
    a=[3,m,m*m-2*m*u]
    for j in range(3,14):a.append(s.expand(m*a[-1]-m*u*a[-2]+u*a[-3]))
    return a
def J(j,d):
    # y=(1+e)/x at x=zeta^(-2).  q is the truncated reciprocal of 1+d*y.
    w=pow(1+d*L(2),-1,p)
    a=1+d*L(-2)
    q=w*(1-d*L(2)*w*e+(L(2)*w)**2*e**2)
    terms=[s.Integer(2),s.Integer(a)]
    for k in range(2,j+1):
        terms.append(s.rem(terms[-1]*a-terms[-2]*a*q,e**3,e,domain=s.ZZ))
    return int(terms[j].coeff(e,2))%p
def main():
    check(s.n_order(2,p)==60)
    pair(1);pair(14)
    P=pow3(M,v)
    for h in [1,14]:
        m=l(1,h)
        f,g=[red(P[j].subs(M,m)-l(j,h)) for j in (7,11)]
        print('triple',h,f,g)
        check(s.degree(f,v)==3 and s.degree(g,v)==5)
        if h==1:check(s.resultant(f,g,v)%p==1)
        else:check(s.gcd(f,g,modulus=p)==v+1)
    m=l(1,14)
    check((r(2)*C(14)-C(8)-z(30))%mod==0)
    D=[s.Integer(2),M*pow(B,-1,p)]
    for j in range(2,14):D.append(s.expand(M*pow(B,-1,p)*D[-1]-D[-2]))
    mat=[]
    for j in [7,11,13]:
        J0=(J(j,1)+J(j,-1))%p
        A=P[j]-c(j)*D[j]
        row=[int(s.diff(A,q).subs({M:m,v:-1}))%p for q in [M,v]]
        row+=[J0*c(j)*pow(B*(1-L(2))*pow(m,-1,p),j,p)%p]
        print('second coefficient',j,J0,'row',row)
        mat.append(row)
    check(mat==[[24,1,56],[55,29,47],[12,10,22]] and s.Matrix(mat).det()%p==58)
    # Contours, gaps and the real paths
    b=val(r(2));G=val(r(6));D0=arb('3.28')
    check(2*b<D0<1+val(r(4)) and D0<val(r(2)+r(3)) and D0<1+arb("12.905")/arb("5.33617"))
    check(0<val(r(2)*C(14)%mod)<1)
    check(G/2+b*(arb.pi()/30).sin()<arb("1.79"))
    check(G-b>1)
    for a,d in [(D0,arb(3)),(2*b,D0)]:
        h=(a-d)/2
        t=(a+d)/2-b
        end=t**2-h**2-b**2+2*h*b*(arb.pi()/15).cos()
        print("gaps",a.str(8),d.str(8),end.str(10))
        check(t>abs(h) and end>0)
        check(t*t-(G-b-h)**2>0)
    print('PASS')
if __name__=='__main__':main()
