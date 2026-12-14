"""Reciprocal constraints at large relative rapidity for the 56 and 66 cuts."""
from itertools import combinations, combinations_with_replacement
from math import prod
from higher_cut import (bt, w, orders, p, root, e, r, triple_gcd, quadruple,
                        quad_lifts, pivot_basis, minors_matrix, powers, one, x, y, plus)
from split_check import mass, name
from sympy import Matrix

pairs = {5: ("AC", "AD", "BB", "BC"),
         6: ("AD", "AF", "BB", "BC", "CC")}
threes = {5: ("AAA", "AAB"), 6: ("AAB", "AAC")}
counts = {(5,1):1, (5,2):5, (6,2):4, (6,3):6}

def val(f,a,b):
    return sum(v*pow(a,m%256,p)*pow(b,m//256,p) for m,v in f.items())%p

def check_sizes():
    d=w.arb("2.436")
    A,B,C,D,F,G,H,J=mass.values()
    assert F+2*B < G+2*B < w.arb('6.46') < 3*d
    assert 2*d+B>G+2*B and A+d>2*B
    assert 2*B>G and 1+C>F and F+d+1>F+2*B
    assert 1+G+d>G+2*B and 2*F>G+2*B-d
    for h in (5,6):
        found=set()
        for k in (5,6): # h is the known group, k the target of the other group
            if k==h==5:continue
            upper=mass[min(h,k)]+2*B-d
            assert upper<5 and upper<mass[h]+1
            for n in range(2,5):
                for t in combinations_with_replacement(bt.I,n):
                    m=sum(mass[i] for i in t)
                    assert m>upper or m<upper
                    if m<upper and m>mass[h]:found.add(name(t))
                    elif m<upper:assert m<mass[h]
        print('known groups',bt.names[h],sorted(found),flush=True)
        assert found==set(pairs[h]+threes[h]+(("AAAA",) if h==6 else ()))
        assert (e(h,11)**3-e(h,7)*e(h,13)**2)%p  # A and unknown W

def check_two(h):
    for pair in pairs[h]:
        i,k=[bt.names.index(a) for a in pair]
        assert i!=h and k!=h
        assert e(i,7)!=e(h,7) and e(k,7)!=e(h,7)
        assert (e(i,11)**3*e(h,7)*e(h,13)**2-e(h,11)**3*e(i,7)*e(i,13)**2)%p
        g=triple_gcd(i,k,h)
        print('pair',h,pair,'gcd degree',g.degree())
        assert 0<=g.degree()<=2

def check_three(h,d):
    f,c,weights=quadruple(h,d)
    basis=pivot_basis(f,weights,52)
    lifts=quad_lifts(h,d)
    assert len(lifts)==len(basis)==counts[h,d]
    det=next(minors_matrix(c))
    for (a,b),t in lifts.items():
        assert b and (d==1 or a)
        assert all(val(row,a,b)==0 for row in f)
        assert val(det,a,b)
    print('triple',h,d,'dimension',len(basis),'det',sorted(val(det,*pt) for pt in lifts))

def check_four():
    f=powers([one,x,plus((r(6)**2,y)),y])
    fs=[plus(f[j],-e(6,j)) for j in orders]
    basis=pivot_basis(fs,(2,4),76)
    assert len(basis)==3
    pts={}
    for t in [(1,3,5,49),(5,7,53,55),(11,55,57,59)]:
        u=bt.plus(bt.mass(1,t[0]),bt.mass(1,t[1]))
        v=bt.plus(bt.mass(1,t[2]),bt.mass(1,t[3]))
        assert bt.plus(u,v)==bt.mass(6)
        a=[pow(root,k,p)*pow(r(6),-1,p)%p for k in t]
        E=[sum(prod(q) for q in combinations(a,k))%p for k in range(1,5)]
        assert E[0]==1 and E[2]==r(6)**2*E[3]%p and E[3]
        pt=E[1],E[3]
        assert all(val(row,*pt)==0 for row in fs)
        # dp_j/de_k = (-1)^(k-1) j h_(j-k), h complete homogeneous.
        hs=[1]
        for j in range(1,29):
            hs.append(sum((-1)**k*v*hs[j-1-k] for k,v in enumerate(E) if k<j)%p)
        det=int(Matrix([[hs[j-k] for k in range(1,5)] for j in orders[:4]]).det())%p
        assert det
        pts[pt]=det
    print('quadruple G dimension',len(basis),'points and scaled determinants',pts)
    assert len(pts)==3

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Use ordinary Python assertions")
    check_sizes()
    assert (e(2,11)**3-e(2,7)*e(2,13)**2)%p  # AA vs B in the two-pair cuts
    for h in (5,6):check_two(h)
    for a in counts:check_three(*a)
    check_four()
    print('PASS 56,66 reciprocal and high-moment rank certificates')

