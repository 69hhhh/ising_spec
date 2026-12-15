"""Joint algebraic separation with spin 7 and 11 only.
Newton sums use elementary symmetric functions.  Work modulo P.
"""
from itertools import combinations_with_replacement
from separate import P, coeff, mass, rows
import sympy as sp

x,y=sp.symbols('x y')

def poly(a):
    return sp.Poly(a,x,y,modulus=P)

def power(es,n):
    m=len(es)
    tab=[poly(m)]
    es=[poly(e) for e in es]
    for d in range(1,n+1):
        z=poly(0)
        for j,e in enumerate(es,1):
            if j<d:z+=(-1)**(j-1)*e*tab[d-j]
            if j==d:z+=(-1)**(j-1)*d*e
        tab.append(z)
    return tab[-1]

def equations(t,i):
    s=mass(i)
    cases=[]
    if len(t)<=3:
        z=[x,y][:len(t)-1]
        z+=[s-sum(z)]
        cases.append(poly(sum(mass(k)**2*sp.prod(z[:j]+z[j+1:]) for j,k in enumerate(t))
                           -s*sp.prod(z)))
        for a in (7,11):
            cases.append(poly(sum(coeff(k,a)*u**a for k,u in zip(t,z))-mass(i,a)))
        return cases
    b2=mass("B")**2 % P
    for a in (7,11):
        q=mass(i,a)
        if t=="AAAA":
            cases.append(power([s,x,s*y,y],a)-poly(q))
            # Inverse variables all scaled by e4 = y.
            cases.append(power([s*y,x*y,s*y**2,y**3],a)-poly(q*y**a))
        elif t=="AAAB":
            # x is the B light-cone variable, y is the product of three A's.
            # Scale direct roots by x, inverse by x*y.
            cases.append(power([x*(s-x), y*x*(s*x-b2),y*x**3],a)
                         +poly(x**a*(coeff("B",a)*x**a-q)))
            cases.append(power([y*(s*x-b2), (s-x)*x**2*y,x**3*y**2],a)
                         +poly(y**a*(coeff("B",a)*pow(b2,a,P)-q*x**a)))
        else:raise AssertionError(t)
    return cases


def test(t,i):
    fs=equations(t,i)
    if len(t)==2:
        assert fs[1].gcd(fs[2]).total_degree()==0
    if len(t)==1:
        assert coeff(i,7)!=coeff(t,7)
    gs=[]
    for f in fs:
        if f.is_zero:continue
        a,b=map(min,zip(*f.monoms()))
        if t=="AAAA":assert a==0
        gs.append(f.exquo(poly(x**a*y**b)))
    gb=sp.groebner([g.as_expr() for g in gs],x,y,order='grevlex',modulus=P)
    if not any(len(g.terms())==1 and (t!="AAAA" or g.degree(x)==0) for g in gb.polys):
        print("possible residual",i,t,[g.as_expr() for g in gb.polys][:4],flush=True)
        return False
    return True

def run():
    if not __debug__:raise RuntimeError("Run without -O")
    m=rows(1)
    pairs=("AA","AA","AA","AB","AC","BB","AF","DD")
    count=0
    for i,pair in zip(m,pairs):
        gap=sum(m[a] for a in pair)
        for n in range(1,5):
            for t in map(''.join,combinations_with_replacement(m,n)):
                if t in (pair,i): continue
                if sum(m[a] for a in t)>gap:continue
                assert sum(m[a] for a in t)<gap
                count+=test(t,i)
        print("Through",i,count,"tables",flush=True)
    assert count==66
    print("All-unit reductions, and positive spin 7/11 pair GCDs PASS")
if __name__=="__main__":run()
