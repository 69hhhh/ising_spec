"""Joint J test and the three low spectator channels, sections 49-51.

Finite checks only. There is no input about actual extra atoms or currents.
"""
from itertools import combinations, combinations_with_replacement
from math import gcd, prod
from sympy import Matrix
from higher_cut import (bt, w, p, root, orders, r, e, X, Y, Z, one, x, y, z,
                        plus, mul, powers, derivative, quadruple, quad_lifts,
                        pivot_basis, minors_matrix, triple_gcd)
from split_check import mass, name
from fg_check import val
from dh_check import rank_witness

A,B,C,D,F,G,H,J=mass.values()
extra=w.arb("2.436")
bounds={1:A+2*D,2:B+2*D,3:J+2*A}
labels=' ABCDFGHJW'
rows={1:['A W AA AB AC BB AAA','A AA','A','A','A'],
      2:['B W AA AB AC AD AF AW BB BC CC AAA AAB AAC','B W AA AB AC','B AA','B AA','B'],
      3:['C W AA AB AC AD AF AG AW BB BC BD BW CC AAA AAB AAC ABB AAAA',
         'C W AA AB AC BB AAA','C W AA AB','C AA','C AA']}
def hand():
    assert J<2*D<2*extra
    witness=int(Matrix([[r(8,j+6*k) for k in range(3)] for j in (7,11,17)]).det())%p
    assert witness==480077
    print('J Hankel determinant',witness)
    for k in (1,2,3):
        j=11 if k==2 else 7
        K=mass[k]
        Y0=2*D-K
        cs=(J**2-K**2-Y0**2)/(2*K*Y0)
        assert cs>(w.arb.pi()/j).cos()
        assert w.val(w.r(k,j))>0>w.val(w.r(8,j))
        assert K+J<bounds[k]<w.arb('6.80')
        print('leg',name((k,)),'order',j,'cosine at upper mass',cs.str(11),
              'upper',bounds[k].str(11))
    for omit in (1,*orders):
        js=[j for j in orders if j!=omit]
        assert gcd(*(j-js[0] for j in js[1:]))==2
        for i in (1,2,3):
            for k in (1,2,3,8):
                if k!=i:rank_witness(i,k,js)
    assert pow(root,4*15,p)==1 and pow(root,4*5,p)!=1 and pow(root,4*3,p)!=1
    assert triple_gcd(1,1,3).degree()==2
    assert bt.plus(bt.mass(1,1),bt.mass(1,-1))==bt.mass(3)
    print('all high two-leg witnesses after one deletion pass')
    assert w.arb('6.80')-1+w.arb('.0001')<w.arb('5.82')<w.arb('5.84')<1+2*extra
    assert w.arb('5.84')-1+w.arb('.0001')<w.arb('4.96')
    assert w.arb('6.80')-2*extra<C and w.arb('6.80')-C < 2*extra
    assert w.arb('6.80')-extra<w.arb('4.37')
    assert w.arb('6.80')-w.arb('4.96')<C
    assert w.arb('6.80')-2<w.arb('4.96')
    print('neutral A and B windows pass')

def groups(high_c=False):
    m={**mass,9:extra}
    for h,U in bounds.items():
        if high_c and h==3:
            U=C+2*D
            assert U<w.arb('6.80')
        else:
            assert h in (1,2) or (h==3 and U-mass[h]<2*D)
        assert U-J<extra and U-extra<5 and U-extra-mass[h]<extra
        for i,P in enumerate([(),(1,),(2,),(3,),(1,1)]):
            found=set()
            for n in range(1,5):
                for t in combinations_with_replacement(m,n):
                    if n==1 and t[0] not in (h,9):continue
                    L=U-extra-sum(m[q] for q in (*t,*P))
                    assert L<0 or L>0
                    if L<0:continue
                    s=''.join(labels[q] for q in t)
                    found.add(s)
                    assert L<1+B
                    if L>2:
                        assert P==() and (t==(h,) or (h==3 and t==(1,1)))
                    if L>1:assert n<=2 or (h==3 and t==(1,1,1))
                    if len(P)==2:assert t==(h,) or (h==3 and t==(1,1))
                    if n>=3 and P:assert h==3 and t==(1,1,1) and P==(1,)
            print(name((h,)),name(P)+'Z',sorted(found))
            assert found==set(rows[h][i].split())

def divide(f,linear,lead):
    # Exact division by a monic x-1 or y-polynomial, in the encoded ring.
    assert linear[lead]==1 and max(linear)==lead
    q={}
    while f:
        t=max(f)
        assert (t//lead)%256
        q[t-lead]=f[t]
        f=plus(f,(-f[t],mul({t-lead:1},linear)))
    return q

def test_basis(f,wt,pts,cap):
    missing=pivot_basis(f,wt,cap)
    assert len(missing)==len(pts)
    assert all(all(val(t,*pt)==0 for t in f) for pt in pts)
    return len(missing)

def abb():
    s=plus(1,z,(-1,x))
    P=powers([s,y])
    ps={j:plus((e(2,j),P[j]),{j:1}) for j in orders}
    f=[plus({m:v for m,v in ps[j].items() if m<Z},-e(3,j)) for j in orders]
    f.append(plus(y,(r(2)**2,mul(x,plus(1,(-1,x)))),(-r(3)**2,mul(x,y))))
    cols=[{j:{m:v for m,v in derivative(ps[j],u).items() if m<Z} for j in orders}
          for u in (X,Y,Z)]
    pts={}
    for a,b in combinations_with_replacement(range(60),2):
        for c in range(60):
            if (r(2)*(pow(root,a,p)+pow(root,b,p))+pow(root,c,p)-r(3))%p:continue
            if bt.plus(bt.plus(bt.mass(2,a),bt.mass(2,b)),bt.mass(1,c))!=bt.mass(3):continue
            pt=pow(root,c,p)*pow(r(3),-1,p)%p, r(2)**2*pow(root,a+b,p)*pow(r(3),-2,p)%p
            pts[pt]=a,b,c
    return f,cols,(1,2,55),pts

def triples():
    for h,d,count in [(2,1,3),(2,2,6),(2,3,8),(3,1,3),(3,2,8),(3,3,6),(3,0,8)]:
        if d==0:
            f,cols,wt,pts=abb()
        else:
            f,cols,wt=quadruple(h,d)
            pts=quad_lifts(h,d)
            if d==1:
                if h==2:f.append(plus(x,(-r(h)**2,y)))
                else:
                    zero=(pow(r(3),-2,p),0)
                    pts[zero]=None
                    assert val(next(minors_matrix(cols[:2])),*zero)
            else:
                f.append(plus(mul(x,plus(1,(-1,x))),(r(d)**2,y),(-r(h)**2,mul(x,y))))
                if h==d:
                    f=[divide(q,plus(x,-1),X) for q in f]
                    pts={pt:t for pt,t in pts.items() if pt[0]!=1}
        assert test_basis(f,wt,pts,52)==count
        det=next(minors_matrix(cols))
        minors=[]
        for pt,t in pts.items():
            if t is None:continue
            assert pt[1] and (d==1 or pt[0]) and val(det,*pt)
            minors.append(val(det,*pt))
            if (h,d)==(3,1):
                for omit in orders:
                    indices=[j for j in orders if j!=omit][:3]
                    assert Matrix([[val(col[j],*pt) for col in cols] for j in indices]).det()%p
        print(name((h,)),'AA'+labels[d] if d else 'ABB',count,sorted(minors),flush=True)

def four():
    s=r(3)**2%p
    inv=pow(s,-1,p)
    f=powers([one,x,plus((s,y)),y])
    fs=[divide(plus(f[j],-e(3,j)),plus(y,(-inv,x),inv**2),Y) for j in orders]
    pts={}
    for t in [(5,17,51,53),(7,9,43,55),(9,11,49,51)]:
        assert bt.plus(bt.plus(bt.mass(1,t[0]),bt.mass(1,t[1])),
                       bt.plus(bt.mass(1,t[2]),bt.mass(1,t[3])))==bt.mass(3)
        a=[pow(root,k,p)*pow(r(3),-1,p)%p for k in t]
        E=[sum(prod(j) for j in combinations(a,k))%p for k in range(1,5)]
        assert E[0]==1 and E[2]==s*E[3]%p and E[3] and (E[1]-inv-s*E[3])%p
        hs=[1]
        for j in range(1,29):
            hs.append(sum((-1)**k*v*hs[j-1-k] for k,v in enumerate(E) if k<j)%p)
        det=int(Matrix([[hs[j-k] for k in range(1,5)] for j in orders[:4]]).det())%p
        assert det
        pts[E[1],E[3]]=det
    assert test_basis(fs,(2,4),pts,68)==3
    print('C AAAA',pts)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Use ordinary Python assertions")
    hand()
    groups()
    triples()
    four()
    print('PASS. The absence of joint J coincidences on the physical spectrum is not tested.')

