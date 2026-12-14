"""Finite parts of the three-rapidity separation in section 55."""
from itertools import combinations
import light_j_check as l
import bootstrap as bt
import amplitudes as amp
from dh_check import quadruple,quad_lifts,minors_matrix,pivot_basis,val,rank_witness,orders
from endpoint_check import geometry

def check():
    if not __debug__: raise RuntimeError('Run without optimization')
    l.groups(high_c=True)
    A,B,C,D,F,G,H,J=l.mass.values()
    assert C+2*D<l.w.arb('6.80') and 2*D-J<l.w.arb('.027')
    assert J+2<C+2*D<J+1+B
    assert B+2*D<J+2 and C+2*D<J+l.extra
    assert C+2*D-J<1+B
    print('New upper end',(C+2*D).str(14))
    geometry()
    div=bt.apply_all(bt.divisors({k:1 for k in (2,10,12,18,20,28)}))
    for c,spectators in [(7,(1,2,3,4)),(8,(1,2,3))]:
        i,k,u,v=bt.tree[c]
        assert bt.plus(bt.mass(i,u),bt.mass(k,-v))==bt.mass(c)
        for m in spectators:
            assert all(amp.status(a,b) in ('spec2_with_CDD','spec3_draft_with_CDD')
                       for a,b in ((m,i),(m,k),(i,k)))
            for sign in (-1,1):
                assert bt.plus(bt.action(div[m,i],(sign*u,)),
                               bt.action(div[m,k],(-sign*v,)))==div[m,c]
    print('Seven channels including C as spectator of DD, 14 divisor identities PASS')
    for i in (1,2,3):rank_witness(i,4,orders)
    f,c,wt=quadruple(4,1)
    assert len(f)==7
    pts=quad_lifts(4,1)
    assert len(pivot_basis(f,wt,52))==len(pts)==2
    det=next(minors_matrix(c))
    values={pt:val(det,*pt) for pt in pts}
    assert values=={(737441,856636):334455,(564542,9840):973104}
    assert set(pts.values())=={(3,5,51),(9,55,57)}
    assert all(all(val(row,*pt)==0 for row in f) for pt in pts)
    print('D from three A, lifts and determinants',pts,values)
    for target,tab in [(j,j+'AA') for j in 'ABC']+[('C','AA'+k) for k in 'ABC']+[('C','AAAA')]:
        allowed=set()
        for n in range(1,len(tab)+1):
            for idx in combinations(range(len(tab)),n):
                left=''.join(sorted(tab[i] for i in idx))
                if len(left)<2 or left=='AA':continue
                rem=''.join(tab[i] for i in range(len(tab)) if i not in idx)
                assert rem in ('','A')
                if rem:assert target in 'BC' and left in ('AB','AC','AAA')
                allowed.add((left,rem))
        print('Middle target',target,tab+'Z','known side, rest',sorted(allowed))
    print('PASS. No test of the strict joint coincidences on the physical spectrum.')

if __name__=='__main__':check()
