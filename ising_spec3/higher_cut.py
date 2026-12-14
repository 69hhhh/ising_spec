"""Extension of the positive-charge separation check to the DF and DG disks."""
from itertools import combinations, combinations_with_replacement
from large_cut import (p,root,orders,r,e,X,Y,Z,one,x,y,z,plus,mul,powers,ideal,
                       sample,lower,algebra,leading,bt)
import windows as w
from flint import nmod_poly

def bounded(out,P):
    m,n,c=P
    if out==(1,1,2,2):
        h=plus(m,(-1,x))
        A=powers([x,y])
        B=powers([h,z])
        f=[plus(mul(x,z),(r(2)**2,mul(h,y)),(-n,mul(y,z)))]
        f.extend(plus(A[j],(e(2,j),B[j]),-c[j]) for j in orders)
        return ideal(f,(1,2,2),40)
    if out==(1,1,2,3):
        h=plus(m,(-1,x),(-1,y))
        A=powers([h,z])
        f=[plus(mul(h,mul(x,y)),(r(2)**2,mul(y,z)),(r(3)**2,mul(x,z)),
                (-n,mul(x,mul(y,z))))]
        f.extend(plus(A[j],(e(2,j),{j:1}),(e(3,j),{j*Y:1}),-c[j]) for j in orders)
        return ideal(f,(1,1,2),39)
    if out==(1,1,1,1,2):
        A=powers([plus(m,(-1,x)),y,mul(plus((n,x),-r(2)**2),z),mul(x,z)])
        f=[plus(A[j],(e(2,j),{j:1}),-c[j]) for j in orders]
        return ideal(f,(1,2,2),44)
    return lower(out,P)

def triple_gcd(i,k,h):
    t=nmod_poly([0,1],p)
    g=nmod_poly([],p)
    for j in orders:
        g=g.gcd(t**j*e(i,j)+(1-t)**j*e(k,j)-e(h,j))
    return g


def minors_matrix(cols):
    from itertools import combinations, permutations
    n=len(cols)
    for js in combinations(orders,n):
        expr=[]
        for perm in permutations(range(n)):
            t=one
            sign=1
            for i,k in enumerate(perm):
                t=mul(t,cols[i][js[k]])
                if any(k>l for l in perm[i+1:]):
                    sign*=(-1)**sum(k>l for l in perm[i+1:])
            expr.append((sign,t))
        yield plus(*expr)

def derivative(f,u):
    return {i-u:v*(i//u%256)%p for i,v in f.items() if (i//u%256)}

def quadruple(h,d):
    # Normalize h to -1. For d=1 three identical A. For d>1 use x=d and two A.
    if d==1:
        t=powers([plus(one,z),x,y])
        weight=(2,3,90)
    else:
        a=powers([plus(1,z,(-1,x)),y])
        t={j:plus(a[j],(e(d,j),{j:1})) for j in orders}
        weight=(1,2,90)
    f=[plus({m:v for m,v in t[j].items() if m<Z},-e(h,j)) for j in orders]
    cols=[{j:{m:v for m,v in derivative(t[j],u).items() if m<Z}
           for j in orders} for u in (X,Y,Z)]
    return f,cols,weight

def quad_lifts(h,d):
    values={}
    for i,k in combinations_with_replacement(range(60),2):
        for t in range(k if d==1 else 0,60):
            if bt.plus(bt.plus(bt.mass(1,i),bt.mass(1,k)),bt.mass(d,t))!=bt.mass(h):
                continue
            a,b,c=[r(j)*pow(root,m,p)*pow(r(h),-1,p)%p
                   for j,m in [(1,i),(1,k),(d,t)]]
            xy=((a*b+a*c+b*c)%p,a*b*c%p) if d==1 else (c,a*b%p)
            values[xy]=(i,k,t)
    return values

def pivot_basis(polys,weights,cap=52):
    def weight(i):
        return (i%256)*weights[0]+(i//256%256)*weights[1]
    mons=sorted((a*X+b*Y for a in range(cap+1) for b in range(cap+1)
                 if weight(a*X+b*Y)<=cap),key=lambda m:(weight(m),m))
    key={v:i for i,v in enumerate(mons)}
    rows={}
    for f in polys:
        if not f:continue
        w0=max(weight(i) for i in f)
        for m in mons:
            if w0+weight(m)>cap:break
            g={key[i+m]:v for i,v in f.items()}
            while g:
                i=max(g)
                if i not in rows:
                    s=pow(g[i],-1,p)
                    rows[i]={j:v*s%p for j,v in g.items()}
                    break
                c=g[i]
                for j,v in rows[i].items():
                    t=(g.get(j,0)-c*v)%p
                    if t:g[j]=t
                    elif j in g:del g[j]
    missing=[m for i,m in enumerate(mons) if i not in rows]
    # Rows eliminate each pivot in terms of strictly smaller monomials.
    missing=[m for m in missing if weight(m)<cap-9]
    assert 0 in missing or 0 in rows
    assert all(weight(m+u)<cap-9 for m in missing for u in [X,Y])
    return missing




triples={(1,1,1):(10,-10),(1,1,2):(6,-6),(1,1,3):(1,-1),
         (1,1,4):None,(1,1,6):None,(1,2,2):(12,-6),(1,2,3):(9,-5),(4,6,1):(23,-5)}
def ratios(i,k,h):
    angle=triples[i,k,h]
    if angle:
        for u,v in [angle,tuple(-q for q in angle)]:
            assert bt.plus(bt.mass(i,u),bt.mass(k,v))==bt.mass(h)
            a,b=[r(j)*pow(root,m,p)*pow(r(h),-1,p)%p for j,m in [(i,u),(k,v)]]
            assert (a+b-1)%p==0 and a*b%p
            assert all((e(i,j)*a**j+e(k,j)*b**j-e(h,j))%p==0 for j in orders)
            def rank(js):
                return any((e(i,j)*e(k,l)*a**(j-1)*b**(l-1)
                            -e(k,j)*e(i,l)*b**(j-1)*a**(l-1))%p
                           for j,l in combinations(js,2))
            assert rank(orders[:3])
            if (i,k,h) in [(1,1,1),(1,1,2),(4,6,1)]:assert rank(orders[3:])
            yield a,b

def check_leading():
    for i,k in combinations(range(1,7),2):
        assert (e(i,7)-e(k,7))%p
        assert (e(i,11)**3*e(k,7)*e(k,13)**2-e(k,11)**3*e(i,7)*e(i,13)**2)%p
    t=nmod_poly([0,1],p)
    for i,k,h in triples:
        g=triple_gcd(i,k,h)
        for a,b in ratios(i,k,h):
            assert g(a)==0
            g=g//(t-a)
        for a in [0,1]:
            while g(a)==0:g=g//(t-a)
        assert g.degree()==0
    print('Triple lifts, ranks, distinct coefficients: PASS')
    for h,d in [(2,1),(4,1),(6,1),(4,6)]:
        f,c,wt=quadruple(h,d)
        v=quad_lifts(h,d)
        assert all(b and (a or d==1) for a,b in v)
        det=next(minors_matrix(c))
        def ev(q):
            return sum(l*pow(a,m%256,p)*pow(b,m//256,p) for m,l in q.items())%p
        for a,b in v:
            assert ev(det)
        all_pts=set(v)
        if h==2:all_pts.add((pow(r(2),-2,p),0))
        if d==6:
            # A+G=D is a relabeling of the D,G,A triangle.
            for a,b in ratios(4,6,1):all_pts.add((-b*pow(a,-1,p)%p,0))
        for a,b in all_pts:
            assert all(not ev(q) for q in f)
        missing=pivot_basis(f,wt)
        assert len(missing)==len(all_pts)
        print('Four:',h,d,'dimension',len(missing),'lifts',list(v.values()),flush=True)

df='AAA AAB AAC AAD ABB ABC ABD ACC BBB BBC AAAA AAAB AAAC AABB AAAAA'.split()
dg=df+'ACD BCC AAAD AABC AAAAB'.split()
def check_target(h):
    A,B,C,D,F,G,H,J=m=[w.val(w.r(i)) for i in range(1,9)]
    a=w.arb
    assert 2*a('2.825')>a('5.645') and a('5.645')-1+a('.00001')<a('4.66')<2*D
    assert a('2.8271')<1+C and a('2.8271')<2*B and a('5.645')<1+2*D
    assert 2*B+D<a('5.645') and 1+C+D<a('5.645') and 2*B>G and 1+C>F
    assert 2*B+D-3< D+G and G-D<a('2.418') and G-D<1 and F-D<1
    tri=(1,3,4) if h==5 else (2,2,4)
    i,k,u,v=(1,3,2,-1) if h==5 else (2,2,1,-1)
    assert bt.plus(bt.mass(i,u),bt.mass(k,v))==bt.mass(h)
    assert D+m[h-1]>D-m[k-1]+m[i-1]
    outs=df if h==5 else dg
    ys=['AAY','ABY']+(['ACY','AAAY'] if h==6 else [])
    for cut in (D+m[h-1],sum(m[j-1] for j in tri)):
        seen=[]
        for n in range(3,6):
            for out in combinations_with_replacement([1,2,3,4,9],n):
                if out==tri:continue
                diff=sum(m[j-1] if j!=9 else a('2.418') for j in out)-cut
                assert diff>0 or diff<0
                if diff<0:seen.append(''.join((bt.names+'Y')[j] for j in out))
        assert set(seen)==set(outs+ys)
        print('Threshold',cut.str(15))
    P=sample([(4,2),(h,1)])
    print('Target',bt.names[h],P[:2]+(P[2][7],),flush=True)
    jobs=set()
    for name in outs:
        out=tuple(bt.names.index(i) for i in name)
        jobs.add(out)
        for size in range(1,len(out)-1):jobs.update(combinations(out,size))
    for out in sorted(jobs,key=lambda k:(len(k),k)):
        deg,piv=bounded(out,P)
        if len(out)==2:assert deg<=13
        if len(out)==3:assert deg<=23
        print(''.join(bt.names[i] for i in out),deg,piv,flush=True)
    print('PASS',bt.names[h])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    algebra()
    leading()
    check_leading()
    check_target(5)
    check_target(6)

