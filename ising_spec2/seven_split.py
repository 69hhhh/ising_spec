"""Finite computations for signed A/B light-cone configurations of size at most seven."""
from aac_fibers import sp,norm,d,x,y,b,gcdX,reduce,check
J=(7,11,13,17,19,23,29)
l=[2,1]
for i in range(2,30):l.append(sp.expand(l[-1]-x*l[-2]))
F=[l[j]-d(j)*l[j].subs(x,y) for j in J]
B=(1+sp.sqrt(5))/2
def Y(f):return sp.Poly(f.subs(b,B),y,extension=sp.sqrt(5))
def main():
    G=[norm(sp.resultant(F[0],H,y)) for H in F[1:3]]
    g=gcdX(G)
    check(g==gcdX([x*(x-1)*(x-2+b)**2*(x-(3-b)/5)]))
    print('AABB common x roots:',sp.factor(g.as_expr(),extension=sp.sqrt(5)))
    def grad(j):
        R=l[j];U=R.subs(x,y)
        return [R.diff(x),-d(j)*U.diff(y),d(j)*(j*U-2*y*U.diff(y))]
    det=sp.Matrix([grad(j) for j in J[:3]]).det()
    for x0,q in [(1,y-1-b),(2-b,y*(y-1)),((3-b)/5,y-(2+b)/5)]:
        h=reduce(sp.gcd,[Y(f.subs(x,x0)) for f in F])
        check(h==Y(q))
        h=h.exquo(h.gcd(Y(y)))
        D=Y(norm(det.subs(x,x0)))
        check(h.gcd(D).degree()==0)
        print('x',x0,'positive-degree restriction',h.as_expr(),'Jacobian coprime')
    check(norm(d(11)**3-d(7)*d(13)**2)!=0)
    # triples normalized by common rescaling and Galois conjugation
    for j in J:
        check(norm(d(j)*d(j).subs(b,1-b))==1)
    g7=gcdX([l[j]-d(j) for j in [7,11]])
    check(g7==gcdX([x-2+b]))
    check(gcdX([l[j]-1 for j in [7,11]])==gcdX([x*(x-1)]))
    print('pairs, triples, Galois exchange PASS')
if __name__=='__main__':main()

