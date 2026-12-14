"""Conditional CH test. First run ff_check for the common algebra."""
from ff_check import (p, root, bt, w, e, r, sample, orders, nmod_poly, nmod_mat,
    triple_gcd, quadruple, quad_lifts, pivot_basis, val, bounded, ideal, combos,
    x,y,z,plus,mul,powers)

target=sample([(3,2),(7,1)])

def known():
    M={i:w.val(w.r(i)) for i in range(1,9)}
    cap=M[3]+M[7]
    assert cap<1+M[3]+M[5]<w.arb('5.95')
    assert cap-2<M[7] and cap-3<M[7]-1<3 and cap-1-M[3]<3
    assert 2*M[3]-1<w.arb('2.99') and M[7]-M[3]>1
    assert M[7]-M[3]<w.arb('2.436') and cap<2*M[5]
    assert M[7]-1>2 and M[7]+M[3]>cap-1
    for i in range(1,8):
        for k in range(1,i):
            for j in (7,11):
                assert (e(i,j)-e(k,j))%p
    nrows=0
    for n in range(2,6):
        dim=[]
        for o in combos(range(1,5),n):
            v=sum(M[i] for i in o)
            if v>cap:continue
            assert v<cap
            if o==(1,2,2,2):
                m,t,c=target
                q=powers([plus(m,(-1,x)),y,z])
                f=[plus((r(2)**2,mul(x,y)),z,(-t,mul(x,z)))]
                f.extend(plus((e(2,j),q[j]),{j:1},-c[j]) for j in orders)
                dim.append(ideal(f,(1,2,3),35))
            else:dim.append(bounded(o,target))
        print('Bounded known rows',n,len(dim),'degree and rank maxima',max(q[0] for q in dim),max(q[1] for q in dim))
        nrows+=len(dim)
    assert nrows==33

def lead():
    t=nmod_poly([0,1],p)
    rows={(1,1,3):(1,-1),(1,2,3):(9,-5),(1,3,3):None,(1,4,3):(17,-4),
          (2,2,3):None,(3,7,3):(26,-2),(1,7,3):None,(2,7,3):None,(4,7,3):None}
    for i,k in [(1,1),(1,2),(1,3),(1,4),(2,2)]:rows[i,k,7]=None
    for (i,k,h),angle in rows.items():
        g=triple_gcd(i,k,h)
        for a in (0,1):
            while g(a)==0:g=g//(t-a)
        if angle is None:assert g.degree()==0
        else:
            for sign in (1,-1):
                u,v=[s*sign for s in angle]
                assert bt.plus(bt.mass(i,u),bt.mass(k,v))==bt.mass(h)
                a=r(i)*pow(root,u,p)*pow(r(h),-1,p)%p
                assert g(a)==0
                g=g//(t-a)
                for j,l in [(7,11),(17,19)]:
                    assert (e(i,j)*e(k,l)*a**(j-1)*(1-a)**(l-1)-e(i,l)*e(k,j)*a**(l-1)*(1-a)**(j-1))%p
            assert g.degree()==0
    print('Leading triples and both rank tests PASS')
    for i,k in [(3,1),(7,1),(7,3)]:
        f,c,wt=quadruple(i,k)
        sols=quad_lifts(i,k)
        pts=set(sols)
        if i==3:pts.add((pow(r(3),-2,p),0))
        assert len(pivot_basis(f,wt))==len(pts)
        assert all(all(val(q,a,b)==0 for q in f) for a,b in pts)
        for a,b in sols:
            assert nmod_mat([[val(col[j],a,b) for col in c] for j in orders[:3]],p).rank()==3
        print('Leading quadruple',i,k,'dimension',len(pts),list(sols.values()))

def double_y():
    m,n,c=target
    h=pow(m*n,-1,p)
    u=nmod_poly([0,1],p);g=u*0
    for j in (7,11):
        d=c[j]*pow(m,-j,p)%p
        a=(r(3,j)*pow(2,-j,p)+r(7,j))*pow(n,-j,p)%p
        q=(u**j-d)*(u-h)**j-(h**j-a*u**j)*(1-u)**j
        assert q.degree()==2*j and q(0)
        g=g.gcd(q)
    assert g.degree()==0
    print('AYY at the CH sample: degree 14,22; gcd 1')

if __name__=='__main__':
    print('CH sample',target)
    double_y()
    lead()
    known()

