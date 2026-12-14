from higher_cut import *
from itertools import combinations_with_replacement as combos
ff=sample([(5,2),(5,1)])

from flint import nmod_mat
import math

def check_known():
    # Rational window enumeration is cross-checked using Arb enclosures.
    masses={i:w.val(w.r(i)) for i in range(1,6)}
    cap=1+masses[3]+masses[5]
    assert cap<w.arb('5.946')
    result={}
    for n in range(2,6):
        for o in combos(range(1,5),n):
            v=sum(masses[i] for i in o)
            if v>cap:continue
            assert v<cap
            if o==(1,2,2,2):
                m,t,c=ff
                q=powers([plus(m,(-1,x)),y,z])
                f=[plus((r(2)**2,mul(x,y)),z,(-t,mul(x,z)))]
                f.extend(plus((e(2,j),q[j]),{j:1},-c[j]) for j in orders)
                result[o]=ideal(f,(1,2,3),35)
            else:result[o]=bounded(o,ff)
    print('Bounded witnesses by slots (including residual systems)')
    for n in (2,3,4,5):print(n,{' '.join(map(str,o)):v for o,v in result.items() if len(o)==n})
    assert len(result)==10+14+7+2
    lower_mass={**masses,5:w.arb('2.436')}
    unknown=[]
    for n in range(3,6):
        for row in combos(range(1,6),n):
            if 5 not in row:continue
            v=sum(lower_mass[i] for i in row)
            if v<cap:unknown.append(''.join('.ABCDY'[i] for i in row))
            else:assert v>cap
    assert set(unknown)==set('AAY ABY ACY ADY BBY AYY AAAY'.split())
    print('Unknown rows:',unknown)
    for i in (1,2,3,4):
        assert (e(i,7)-e(5,7))%p and (e(i,11)-e(5,11))%p
        assert (e(5,7)**5*e(i,11)**3-e(5,11)**3*e(i,7)**5)%p
    assert 2*masses[5]>w.arb('5.912') and 2*masses[5]<cap
    assert (cap-1)/2<w.arb('2.48') and cap-3<masses[5]
    print('Mass sample and first two distinct homogeneous coefficients: PASS')

def lead_three():
    t=nmod_poly([0,1],p)
    table={(1,1,5):None,(1,2,5):None,(1,3,5):(2,-1),(1,4,5):(8,-3),
           (2,2,5):(4,-4),(5,5,1):None,(5,5,2):None,(5,5,3):None,
           (5,5,4):(11,-11),(2,2,2):(10,-10)}
    for (i,k,h),angles in table.items():
        g=triple_gcd(i,k,h)
        if angles is None:
            assert g.degree()==0
        else:
            if i==k==h:g=g//(t*(t-1))
            assert g.degree()==2
            vals=[]
            for sign in (1,-1):
                u,v=[sign*s for s in angles]
                assert bt.plus(bt.mass(i,u),bt.mass(k,v))==bt.mass(h)
                a=r(i)*pow(root,u,p)*pow(r(h),-1,p)%p
                assert not g(a) and a not in vals
                vals.append(a)
                assert (e(i,7)*e(k,11)*a**6*(1-a)**10-e(i,11)*e(k,7)*a**10*(1-a)**6)%p
            print('Leading triple',i,k,h,angles)
    # Reduction cannot lose a root at infinity: first nonzero coefficient
    # is a unit. For a triple with identical first two slots the degree drops by one.
    for i,k,h in table:
        for j in (7,11,13):
            assert (e(i,j)-e(k,j))%p if i!=k else j*e(i,j)%p

def val(g,a,b):
    return sum(v*pow(a,m%256,p)*pow(b,m//256%256,p) for m,v in g.items())%p

def lead_four():
    f,cols,wt=quadruple(5,1)
    assert pivot_basis(f,wt)==[0]
    sol=quad_lifts(5,1)
    assert len(sol)==1
    for (a,b),angles in sol.items():
        assert all(val(g,a,b)==0 for g in f)
        assert nmod_mat([[val(c[j],a,b) for c in cols] for j in orders[:3]],p).rank()==3
        print('AAAF lift and rank 3',angles)
    # F components sum to 1+z; the two A components sum to -1.
    ps=powers([plus(1,z),x]);qs=powers([one,y])
    pol=[plus((e(5,j),ps[j]),(-1,qs[j])) for j in orders]
    f=[{m:v for m,v in row.items() if m<Z} for row in pol]
    assert len(pivot_basis(f,(1,1,90),32))==2
    pts=set()
    for u,v in [(12,4),(14,12)]:
        assert bt.plus(bt.mass(5,u),bt.mass(5,-u))==bt.plus(bt.mass(1,v),bt.mass(1,-v))
        d=(r(5)*(pow(root,u,p)+pow(root,-u,p)))%p
        a=r(5)**2*pow(d,-2,p)%p;b=pow(d,-2,p)
        assert all(val(row,a,b)==0 for row in f)
        assert nmod_mat([[val(derivative(row,k),a,b) for k in (X,Y,Z)] for row in pol[:3]],p).rank()==3
        pts.add((a,b))
    assert len(pts)==2
    print('FFAA nonzero pair sums: dimension 2, both ranks 3')

def two_unknown():
    u=nmod_poly([0,1],p)
    g=nmod_poly([],p)
    h=2
    for j in (7,11):
        # d=h/u. Clear u^j and remove the diagonal factor u^2-h.
        v=r(5)**2*h%p
        a,b=2,1
        for _ in range(j-1):a,b=b,(b-v*a)%p
        d=b*e(5,j)%p
        poly=(u**j-d)*(u-h)**j-(h**j-d*u**j)*(1-u)**j
        q,rem=divmod(poly,u**2-h)
        assert not rem and q.degree()==2*j-2 and q(0)
        g=g.gcd(q)
    assert g.degree()==0
    print('AYY: degree 12 and 20 after removing diagonal, gcd 1')

if __name__=='__main__':
    print('FF sample',ff)
    lead_three()
    lead_four()
    two_unknown()
    check_known()

