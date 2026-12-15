"""Fold two scalar fusion relations into E8 identically over the rational function field."""
from sympy.polys.rings import ring
from sympy import ZZ

R,*v = ring("a,b,c,d,e,f,g,h",ZZ)
one=R.one


def reduce_pair(a,b):
    if not a:
        return (R.zero,one)
    common=a.gcd(b)
    return a.exquo(common),b.exquo(common)


class Frac:
    def __init__(self,a,b=one):
        assert b
        self.a,self.b = reduce_pair(a,b)

    def __add__(x,y):
        return Frac(x.a*y.b+y.a*x.b,x.b*y.b)

    def __sub__(x,y):
        return Frac(x.a*y.b-y.a*x.b,x.b*y.b)

    def __mul__(x,y):
        return Frac(x.a*y.a,x.b*y.b)

    def __truediv__(x,y):
        return Frac(x.a*y.b,x.b*y.a)

    def __eq__(x,y):
        return x.a*y.b==y.a*x.b


I=Frac(one)
rows=[[I]+[Frac(t) for t in v[j:j+4]]+[I] for j in (0,4)]
for i in range(1,17):
    z=rows[i]
    rows.append([I]+[(z[j]+z[j-1]*z[j+1])/rows[i-1][j] for j in range(1,5)]+[I])
assert all(rows[i+8]==rows[i][::-1] for i in range(10))


def at(k,j):
    assert k%2==0
    return rows[(k//2*13)%16][j]


def x(k):
    return at(k,1)


def r(k):
    return at(k,3)


def d(k):
    return at(k+19,2)*x(k-37)-x(k+9)


def C(f,n,k):
    if n==0: return I
    if n==1: return f(k)
    return f(k-n+1)*C(f,n-1,k+1)-C(f,n-2,k+2)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Do not disable Python assertions.")
    print("Period 16 and reflection of four-row rational recurrence PASS")
    assert C(x,5,0)==C(r,3,0)
    print("Two continuants for node 8 agree PASS")
    assert d(-1)*d(1)==I+C(x,5,0)
    assert d(1)==at(1-19,2)*x(1+37)-x(1-9)
    print("Node 4 endpoint and spectral reflection PASS")
    assert C(x,5,0)*C(x,5,2)==I+C(x,4,1)*C(r,2,1)*d(1)
    print("Node 8 branching PASS")
    print("Exact rational identities in 8 indeterminates over Q. No TBA input.")

