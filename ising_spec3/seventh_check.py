"""Exact algebra and strict margins used in sections 21-23.
Run after higher_cut.py for the reused leading configurations.
"""
from itertools import combinations, combinations_with_replacement
import higher_cut as h
from higher_cut import (p, r, e, bt, w, orders, sample, bounded, quadruple,
                        quad_lifts, minors_matrix, pivot_basis, ratios, triple_gcd)
from flint import nmod_poly, arb

def geometry():
    A,B,C,D,F,G,H,J=m=[w.val(w.r(i)) for i in range(1,9)]
    g=arb.pi()/30
    for i,k,j,s,t,l in [(1,1,3,3,1,2),(1,3,5,1,-2,-1),(3,3,7,2,-2,0),
                        (1,5,7,3,-1,0),(4,4,8,1,-1,0),(1,2,4,5,-3,0)]:
        assert bt.plus(bt.mass(i,s),bt.mass(k,t))==bt.mass(j,l)
    assert w.val(w.r(7,11))<0 and H<1+F and F<arb('2.98')<1+C
    assert 1+F-B<arb('2.60')<1+B
    for i,cut,ell,nx,ex in [(A,'2.98','1.44','.46','2.452'),(B,'2.60','1.64','.18','2.252')]:
        l=arb(ell)
        lam=(2+1+F-arb(cut))/2
        assert (i*i+l*l+2*i*l*(29*g).cos()).sqrt()<arb(nx)<2-lam
        assert H-l<arb(ex)<1+F-lam and l<lam
        assert 1+F-i<arb(cut)
    y0=arb('2.418')
    assert A+B+F<arb('5.645') and B+H<A+B+F
    assert H-B<y0 and H-1>y0 and A+B+F-3<H-1
    assert A+B+F-3<1+B and F-D<y0
    for i in (B,H,D,F):
        assert (i-(A+B+F-3)>0) or (y0-i>0)
    assert 1+F-B<arb('2.34') and H-B<arb('2.28')
    assert y0>D and H-1<F and A+B+F-2<H
    for cut in (B+H,A+B+F):
        seen=[]
        for n in range(3,6):
            for out in combinations_with_replacement([1,2,3,4,9],n):
                d=sum(m[i-1] if i!=9 else y0 for i in out)-cut
                assert d>0 or d<0
                if d<0:seen.append(''.join((bt.names+'Y')[i] for i in out))
        assert set(seen)==set(known+['AAY','ABY','ACY','AAAY'])
        print('Threshold',cut.str(15),*seen)
    print('AAC residues, antipodal margins and thresholds PASS')

def ranks():
    for i,k in combinations(range(1,8),2):
        assert (e(i,7)-e(k,7))%p and (e(i,11)-e(k,11))%p
        assert (e(i,11)**3*e(k,7)*e(k,13)**2-e(k,11)**3*e(i,7)*e(i,13)**2)%p
    t=nmod_poly([0,1],p)
    for (i,k,z),angles in { (1,1,5):None,(1,1,7):None,(2,7,1):None,
                             (4,5,1):(19,-8),(1,1,2):(6,-6) }.items():
        h.triples[i,k,z]=angles
        g=triple_gcd(i,k,z)
        for a,b in ratios(i,k,z):
            assert g(a)==0
            g=g//(t-a)
            assert any((e(i,j)*e(k,l)*a**(j-1)*b**(l-1)
                        -e(k,j)*e(i,l)*b**(j-1)*a**(l-1))%p
                       for j,l in combinations(orders[3:],2))
        assert g.degree()==0
    for i,d in [(7,1),(7,2),(5,1),(4,5)]:
        f,cols,wt=quadruple(i,d)
        v=quad_lifts(i,d)
        det=next(minors_matrix(cols))
        def ev(poly):
            return sum(y*pow(a,m%256,p)*pow(b,m//256,p) for m,y in poly.items())%p
        for a,b in v:
            assert b and (d==1 or a)
            assert ev(det)
        pts=set(v)
        if d==5:
            for a,b in ratios(4,5,1):pts.add((-b*pow(a,-1,p)%p,0))
        for a,b in pts:assert all(not ev(poly) for poly in f)
        miss=pivot_basis(f,wt)
        assert len(miss)==len(pts)
        print('Quartet',i,d,'dimension',len(miss),'lifts',list(v.values()),flush=True)
    print('All new leading forms PASS')
known=h.df+['ACD','AAAD']

def check_sample():
    P=sample([(2,2),(7,1)])
    print('BH finite-field sample',*P[:2],P[2][7],flush=True)
    jobs=set()
    for label in known:
        out=tuple(bt.names.index(i) for i in label)
        jobs.add(out)
        for size in range(1,len(out)-1):jobs.update(combinations(out,size))
    for out in sorted(jobs,key=lambda z:(len(z),z)):
        deg,piv=bounded(out,P)
        if len(out)==2:assert deg<=13
        if len(out)==3:assert deg<=23
        print(''.join(bt.names[i] for i in out),deg,piv,flush=True)
    print('BH bounded systems PASS')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    geometry()
    ranks()
    check_sample()
