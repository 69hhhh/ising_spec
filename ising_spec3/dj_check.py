"""Algebra for the D,J separation test below 7.19. See the accompanying research draft."""
from light_j_check import (w,r,e,orders,p,root,val,X,Y,Z,one,x,y,z,plus,mul,powers,
                           derivative,quadruple,quad_lifts,minors_matrix,rank_witness,
                           bt,A,B,C,D,F,G,H,J)
from itertools import combinations
from flint import nmod_mat
from sympy import Matrix

def check_unit(rows,wt,cap):
    def weight(i):
        return (i%256)*wt[0]+(i//256%256)*wt[1]
    basis=sorted((i+Y*j for i in range(cap+1) for j in range(cap+1)
                  if weight(i+Y*j)<=cap),key=lambda k:(weight(k),k))
    pos={v:i for i,v in enumerate(basis)}
    M=[]
    for f in rows:
        if not f:continue
        k=max(weight(i) for i in f)
        for m in basis:
            if weight(m)+k>cap:break
            M.append({pos[m+i]:c for i,c in f.items()})
    mat=nmod_mat(len(M),len(basis),p)
    for i,row in enumerate(M):
        for j,v in row.items():mat[i,j]=v
    rank=mat.rank()
    for i in range(len(M)):mat[i,0]=0
    lower=mat.rank()
    print('constant test',wt,cap,len(M),len(basis),rank,lower,flush=True)
    return rank>lower

def quotient(f,poly):
    q={}
    while f:
        k=max(f)
        m=k-2
        assert k%256>=2
        q[m]=f[k]*pow(poly[2],-1,p)%p
        f=plus(f,(-q[m],mul({m:1},poly)))
    return q

def aaab():
    # x is B, A elementary symmetric functions are 1-x, (D^2*x-B^2)*y, x*y.
    s=plus(1,(-1,x))
    t=plus((r(4)**2,x),-r(2)**2)
    pair=plus(mul(s,t),(-1,x))
    E=[s,mul(t,y),mul(x,y)]
    a=powers(E)
    rows=[quotient(plus(a[j],(e(2,j),{j:1}),-e(4,j)),pair) for j in orders]
    c=[one]
    for j in range(1,17):
        c.append(plus(*[((-1)**k,mul(v,c[j-1-k])) for k,v in enumerate(E) if k<j]))
    cols=[{j:c[j-k] for j in orders[:4]} for k in range(1,4)]
    cols.append({j:{j-1:e(2,j)} for j in orders[:4]})
    det=next(minors_matrix(cols))
    print('AAAB',flush=True)
    assert check_unit(rows+[det],(1,1),52)

def abc():
    q=plus(1,(-1,x),(-1,y))
    rows=[plus({j:1},(e(2,j),{j*Y:1}),(e(3,j),powers([q])[j]),-e(4,j)) for j in orders]
    rows.append(plus(mul(y,q),(r(2)**2,mul(x,q)),(r(3)**2,mul(x,y)),(-r(4)**2,mul(mul(x,y),q))))
    cols=[{j:mul({0:e(i,j)},powers([v])[j-1]) for j in orders[:3]} for i,v in enumerate([x,y,q],1)]
    det=next(minors_matrix(cols))
    print('ABC',flush=True)
    assert check_unit(rows+[det],(1,1),38)

def aad():
    f,c,wt=quadruple(4,4)
    f.append(plus(mul(x,plus(1,(-1,x))),(r(4)**2,y),(-r(4)**2,mul(x,y))))
    from light_j_check import divide
    rows=[divide(t,plus(x,-1),1) for t in f]
    det=next(minors_matrix(c))
    print('AAD',flush=True)
    assert check_unit(rows+[det],(1,2),40)

def rank_tests():
    from flint import nmod_poly
    from fh_check import three,four
    for k in (1,2,3):
        for target in (4,8):
            for deleted in orders:
                rank_witness(k,target,[j for j in orders if j!=deleted])
    for i in (4,8):
        d=Matrix([[r(i,j) for j in a] for a in ((7,13,19),(11,17,23),(17,23,29))]).det()%p
        print('Hankel determinant',i,d)
        assert d in (262598,480077)
    for k in (1,2):
        f,c,wt=quadruple(4,k)
        if k==2:
            from higher_cut import pivot_basis
            assert len(pivot_basis(f,wt,52))==10
            for b in (57,3):
                t=r(2)*pow(root,b,p)*pow(r(4),-1,p)%p
                assert all(val(q,t,0)==0 for q in f)
                assert (pow(1-t,6,p)*e(2,11)*pow(t,10,p)-pow(1-t,10,p)*e(2,7)*pow(t,6,p))%p
                print('AAB extra zero-component rank',t)
        v=quad_lifts(4,k)
        assert len(v)==(2 if k==1 else 8)
        dets=list(zip(combinations(orders,3),minors_matrix(c)))
        for pt in v:
            for j in orders:
                assert any(val(z,*pt)!=0 for js,z in dets if j not in js)
        print('D triple rank after deletion',k,len(v))
    g=nmod_poly([],p)
    for j in orders[:3]:
        t=nmod_poly([0,1],p)
        f=t**j+e(2,j)*(1-t)**j-e(4,j)
        g=g.gcd(f)
    assert g.degree()==2
    print('D from AB',g)
    for a0,b0 in [(5,57),(55,3)]:
        assert bt.plus(bt.mass(1,a0),bt.mass(2,b0))==bt.mass(4)
        col1=[pow(root,a0*(j-1),p) for j in orders]
        col2=[pow(root,b0*(j-1),p)*r(2,j)%p for j in orders]
        ex=[(j-7)//2 for j in orders]
        g=nmod_poly([],p)
        for i,j,k in combinations(range(7),3):
            f=[0]*12
            for a,b,c in [(i,j,k),(j,k,i),(k,i,j)]:
                f[ex[c]]=(col1[a]*col2[b]-col1[b]*col2[a])%p
            if k==6 and (i,j)==(0,1):assert f[11]
            g=g.gcd(nmod_poly(f,p))
        d=Matrix([[col1[i],col2[i],ex[i]*col1[i]] for i in range(3)]).det()%p
        assert g==nmod_poly([-pow(root,2*a0,p),1],p) and d
        print('AAAB cancellation',a0,b0,g,d)
    three(4,1,3)
    three(4,2,1)
    four(4)

def bounds():
    a=w.arb
    t=a('2.601')
    u=a('7.19')
    assert D+J<u<D+2*D and u-D<2*D
    assert a('6.20')-1+a('.0001')<a('5.201')<2*t
    assert a('6.197')<a('6.199')<1+2*t
    assert u<2*t+C and u-t<a('4.59')
    assert u-1+a('.0001')<a('6.197')
    assert a('6.199')-1+a('.0001')<a('5.201')
    assert u-a('5.201')<C
    assert u-2*a('2.436')<D and u-2*a('2.436')<A+B
    assert 2*D-J>a('.026')
    k=a('1.64')
    assert (J+2*D-a('6.32'))/2<k
    assert k*a('.0055')/(1-(k/J).sqrt())**2<a('.053')
    assert k*a('.0055')/(1-k/J)<a('.01374')
    assert a('.01374')/(1-k/D)<a('.0433')
    assert 2*a('.01374')/a('.213')<a('.13')
    assert a('.0218')*23-a('.21')*(2*a('.0433')/D*23).sqrt()>a('.30')
    assert (a('.022').sqrt()+(a('.0433')/D/12).sqrt())**2<a('.10')
    assert ((a('.022')*12).sqrt()+(a('.0433')/D).sqrt())**2<a('.43')
    assert (a('.0055').sqrt()+(a('.053')/J).sqrt())**2<a('.033')
    assert a('.026')*(a('1.967')-a('.43'))/2>a('.01374')
    from itertools import combinations_with_replacement
    from split_check import mass,name
    assert 2*D+J>a('9.59') and a('6.32')>J and 4*2*D*a('6.32')>J**2
    assert J+a('2.436')>a('6.32') and 2*a('2.436')+B>a('6.32')
    exp=['D W AB AC AD AF AG BB BC BD BF CC CD AW BW CW AAA AAB AAC AAD ABB ABC AAW AAAA AAAB',
         'D W AB AC AD BB BC AW AAA AAB','D W AB AC AAA','D W AB','D W AB']
    lo=a('2.436')
    for idx,Q in enumerate((lo,lo+1,lo+B,lo+C,lo+2)):
        rows=set()
        for l in range(1,5):
            for t0 in combinations_with_replacement(range(1,10),l):
                mp=sum(mass[j] if j<9 else lo for j in t0)
                if l==1 and t0[0] not in (4,9):continue
                if l>1 and mp<a('2.618'):continue
                name0=''.join(' ABCDFGHJW'[j] for j in t0)
                if mp+Q<u:
                    rows.add(name0)
                    room=u-mp-Q
                    if room>2:assert idx==0 and name0 in ('D','W','AB')
                    if room>1:assert idx<=1 and name0 in exp[idx+1].split()
        assert rows==set(exp[idx].split()),(rows,exp[idx])
        print('budget',idx,sorted(rows))
    print('Threshold and JJ geometry PASS')

if __name__=='__main__':
    bounds()
    rank_tests()
    aaab()
    abc()
    aad()
    print('PASS. No low-spectrum hypothesis was numerically assumed or verified.')

