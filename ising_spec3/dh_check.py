"""Checks for the two chiral expansions on the 47 cut, section 48."""
from itertools import combinations, combinations_with_replacement
from higher_cut import (bt,w,p,orders,e,r,quadruple,quad_lifts,minors_matrix,
                        pivot_basis,plus,mul,x,y)
from split_check import mass,name
from fg_check import val

def rank_witness(i,k,indices):
    # Proportional high-moment columns would give e_k/e_i = C q^(j-1).
    for a,b,c in combinations(indices,3):
        t,u,v=[e(k,j)*pow(e(i,j),-1,p)%p for j in (a,b,c)]
        if (t**(c-b)*v**(b-a)-u**(c-a))%p:
            return a,b,c
    raise AssertionError((i,k,indices))

def check():
    if not __debug__:raise RuntimeError("Run without -O")
    a=w.arb
    A,B,C,D,F,G,H,J=mass.values()
    z=a("2.436")
    U=D+1+F
    assert D<z and U<a("6.46")<2*z+B
    assert B+z>1+F and 2+z>1+F and U-z<4
    assert D+H<U and D+H>abs(D-F)+1
    assert U-2*z<B and U-D-z<B and U-D-z<2
    assert 1+B+1+z<U and 1+C+1+z>U
    assert U-1-z<3 and U-1-z<2*B
    assert U-2*z-1<1
    assert H-1>z and F>H-1
    assert bt.plus(bt.mass(1,3),bt.mass(5,-1))==bt.mass(7)
    combos=set()
    for n in (2,3):
        for t in combinations_with_replacement(bt.I,n):
            M=sum(mass[i] for i in t)
            if M>D and M<U-z:
                combos.add(name(t))
                if n==2:
                    rank_witness(t[0],4,orders)
    assert combos==set('AB AC AD BB BC AAA AAB'.split())
    print('47 thresholds', (D+H).str(16),U.str(16),'known D groups',sorted(combos))
    for i,k in [(1,4),(1,7)]:
        print('rank after deleting one order',name((i,k)),
              [rank_witness(i,k,[j for j in orders if j!=d]) for d in (1,*orders)])
    for d in (1,2):
        f,c,wt=quadruple(4,d)
        if d==2:
            f.append(plus(mul(x,plus(1,(-1,x))),(r(d)**2,y),(-r(4)**2,mul(x,y))))
        basis=pivot_basis(f,wt,52)
        pts=quad_lifts(4,d)
        assert len(basis)==len(pts)==(2 if d==1 else 8)
        det=next(minors_matrix(c))
        for (a,b),t in pts.items():
            assert b and (a or d==1)
            assert all(val(row,a,b)==0 for row in f)
            assert val(det,a,b)
        print('triple',d,'rank',len(basis),'minors',sorted(val(det,*pt) for pt in pts))
    print('PASS 47. No test of the actual low-mass joint charges.')
if __name__=='__main__':check()

