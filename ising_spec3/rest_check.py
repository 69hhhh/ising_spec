"""Triangular system for coinciding static values of Z in AAZ, section 56.
The only modular computations are upper bounds on degrees. The 15 lifts
and the tangency along s*y = constant are verified in Q(zeta_60).
"""
from static_check import linear, p, r, root
import windows as w
from flint import fmpz_poly

orders=(7,11,13,17,19,23,29)

def rec(j,sign):
    # sign=+1 gives R_j, sign=-1 gives T_j
    a=fmpz_poly([1])
    b=fmpz_poly([3*sign,1])
    for k in range(3,j,2):a,b=b,fmpz_poly([2*sign,1])*b-a
    return b

def FF(j,s):
    y=linear(0)
    R,T=rec(j,1),rec(j,-1)
    def ev(Q,z): return sum(int(b)*z**k for k,b in enumerate(Q.coeffs()))
    return ev(R,s*y)*r(8,j)-ev(R,r(8)**2*y)*(r(8)*int(T(s))%p)

def result(j):
    d=6*(j//2)
    R=linear(0)*0
    q=linear(0)**0
    for i in range(d+1):
        f,g=FF(7,i),FF(j,i)
        assert (f.degree(),g.degree())==(3,j//2)
        R+=q*((int(f.resultant(g))-int(R(i)))*pow(int(q(i)),-1,p)%p)
        q*=linear(-i)
    assert R.degree()==d
    return R

def cc(k):
    return (2*w.E+w.z(k)+w.z(-k))%w.mod

def exact(j,s,x,tangent):
    J=w.r(8)
    R,T=rec(j,1),rec(j,-1)
    def ev(Q,z):
        return sum(int(b)*(z**k%w.mod) for k,b in enumerate(Q.coeffs()))%w.mod
    z=w.prod(w.prod(x,J**2%w.mod),w.inv(s))
    a,b=ev(T,s),ev(R,z)
    assert w.prod(w.r(8,j),ev(R,x))==w.prod(w.prod(J,a),b)
    if tangent:
        assert w.prod(w.prod(s,ev(T.derivative(),s)),b)==w.prod(w.prod(a,z),ev(R.derivative(),z))

table={2:[2,3,4],4:[4],5:[1],8:[3],12:[1,3],14:[2,3],16:[2],20:[1,2],24:[1],25:[1]}

def check():
    if not __debug__:raise RuntimeError("Run without optimization")
    assert w.val(w.r(8,7))<0
    assert w.val(w.r(8))+w.arb('2.436')>7+w.arb(1)/7
    assert w.fmpz(p).is_prime() and pow(root,60,p)==1
    assert all(pow(root,k,p)!=1 for k in [30,20,12])
    assert all(v<60 and v>0 for v in table)
    h=result(11).gcd(result(13))
    assert h.degree()==16 and sum(map(len,table.values()))==15
    def reduce(z):
        return sum(int(b)*pow(root,i,p) for i,b in enumerate(z.coeffs()))%p
    def modcc(k):
        return (2+pow(root,k,p)+pow(root,-k,p))%p
    assert all(reduce(w.r(8,j))==r(8,j) for j in (1,*orders))
    assert reduce(w.mod)==0
    assert len({modcc(v) for v in table})==len(table)
    for v,idx in table.items():
        sm=modcc(v)
        s=cc(v)
        assert sm and reduce(s)==sm
        poly=FF(7,sm)
        assert poly.degree()==3
        g=poly
        for j in orders[1:]:g=g.gcd(FF(j,sm))
        assert g.degree()==len(idx)
        ys=set()
        for i in idx:
            x=cc(2*i)-4*w.E
            ym=reduce(x)*pow(sm,-1,p)%p
            assert g(ym)==0 and poly.derivative()(ym)!=0
            ys.add(ym)
            for j in orders:exact(j,s,x,v==20 and i==1)
        assert len(ys)==len(idx)
        mult=len(idx)+(v==20)
        q=linear(-sm)**mult
        assert not h%q
        h=h//q
        print('v',v,'s',sm,'indices',idx,'multiplicity',mult,'fiber bound',g.degree())
    assert h.degree()==0
    print('PASS. GCD degree 16, 15 exact pairs and multiplicity at least two at (20,1). Static model data not tested.')

if __name__=='__main__':check()
