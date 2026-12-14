"""Finite-field witnesses for closed positive-charge images, using valuation lemmas.
No extension-field solver is required: every successful check obtains 1 by
ordinary row operations. See large_cut.tex for the separate escape analysis.
"""
from itertools import combinations_with_replacement
from functools import cache
from math import isqrt

import bootstrap as bt

p=1000081
root=860013
orders=(7,11,13,17,19,23,29)
@cache
def r(i,j=1):
    return sum(pow(root,j*h,p) for h in bt.words[i])%p
@cache
def e(i,j):
    return (r(i,j)*pow(r(i),-j,p))%p

# monomials in three variables, lex on (weight,z,y,x) after weighting
X,Y,Z=1,256,65536
one={0:1}
x,y,z=({i:1} for i in (X,Y,Z))

def plus(*terms):
    a={}
    for arg in terms:
        if isinstance(arg,int):arg={0:arg}
        c,b=arg if isinstance(arg,tuple) else (1,arg)
        for i,v in b.items():a[i]=(a.get(i,0)+c*v)%p
    return {k:v for k,v in a.items() if v}
def mul(a,b):
    out={}
    for i,c in a.items():
        for j,v in b.items():
            out[i+j]=(out.get(i+j,0)+c*v)%p
    return {k:v for k,v in out.items() if v}
def powers(el,n=29):
    """Power sums of a multiset specified by its elementary symmetric functions."""
    d=len(el)
    rows=[{0:d}]
    for k in range(1,n+1):
        row=[((-1)**i,mul(a,rows[k-i-1])) for i,a in enumerate(el) if i+1<k]
        if k<=d:row.append((k*(-1)**(k-1),el[k-1]))
        rows.append(plus(*row))
    return rows

def ideal(polys,weights,cap=46):
    """Search a degree-filtered Macaulay matrix for a nonzero constant."""
    def weight(i):
        return (i%256)*weights[0]+(i//256%256)*weights[1]+(i//65536)*weights[2]
    rank={}
    for a in range(cap//weights[0]+1):
        for b in range((cap-weights[0]*a)//weights[1]+1):
            for c in range((cap-weights[0]*a-weights[1]*b)//weights[2]+1):
                i=a*X+b*Y+c*Z
                rank[i]=(weight(i),i)
    mons=sorted(rank,key=rank.get)
    key={v:i for i,v in enumerate(mons)}
    groups=[[] for _ in range(cap+1)]
    for f in polys:
        if not f:continue
        w=max(weight(i) for i in f)
        for m in mons:
            if w+weight(m)>cap:break
            groups[w+weight(m)].append((f,m))
    rows={}
    for d,group in enumerate(groups):
        for f,m in group:
            g={key[i+m]:v for i,v in f.items()}
            while g:
                i=max(g)
                if i==0:
                    assert g[0]%p
                    return d,len(rows)+1
                if i not in rows:
                    w=pow(g[i],-1,p)
                    rows[i]={j:v*w%p for j,v in g.items()}
                    break
                c=g[i]
                for j,v in rows[i].items():
                    t=(g.get(j,0)-c*v)%p
                    if t:g[j]=t
                    elif j in g:del g[j]
    raise ArithmeticError((cap,len(rows),len(mons)))

def sample(target):
    # one negative light-cone multiplier per input
    m=sum(t*r(i) for i,t in target)%p
    n=sum(pow(t,-1,p)*r(i) for i,t in target)%p
    c={j:sum(pow(t,j,p)*r(i,j) for i,t in target)%p for j in orders}
    assert m*n%p and all((m*n-r(i)**2)%p for i in range(1,5))
    return m,n,c

def lower(out,P):
    # These systems include zero roots: no saturation by the variable product.
    m,n,c=P
    if len(out)==1:
        assert (m*n-r(out[0])**2)%p
        return 0,1
    if len(set(out))==1:
        i=out[0]
        a=pow(r(i),-2,p)*n%p
        if len(out)==5:
            ps=powers([{0:m},x,y,plus((a,z)),z])
            w=(2,3,4)
        elif len(out)==4:
            ps=powers([{0:m},x,plus((a,y)),y])
            w=(2,3,70)
        elif len(out)==3:
            ps=powers([{0:m},plus((a,x)),x])
            w=(2,70,70)
        else:
            ps=powers([{0:m},{0:pow(a,-1,p)}])
            w=(70,70,70)
        bound={2:13,3:23}.get(len(out),29)
        return ideal([plus((e(i,j),ps[j]),-c[j]) for j in orders if j<=bound],w)
    if len(out)==4 and out[:3]==(1,1,1):
        h=out[3]
        A=powers([plus(m,(-1,x)),y,z])
        f=[plus(mul(x,y),(r(h)**2,z),(-n,mul(x,z)))]
        f.extend(plus(A[j],(e(h,j),{j:1}),-c[j]) for j in orders)
        return ideal(f,(1,2,3),36)
    if len(out)==2:
        i,k=out
        a,b=x,plus(m,(-1,x))
        f=[plus((r(i)**2,b),(r(k)**2,a),(-n,mul(a,b)))]
        t=powers([b])
        f.extend(plus((e(i,j),{j:1}),(e(k,j),t[j]),-c[j]) for j in orders[:3])
        return ideal(f,(1,70,70),32)
    if len(out)==3:
        i,k,h=out
        a,b,d=x,y,plus(m,(-1,x),(-1,y))
        f=[plus((r(i)**2,mul(b,d)),(r(k)**2,mul(a,d)),(r(h)**2,mul(a,b)),
                (-n,mul(mul(a,b),d)))]
        t=powers([d])
        f.extend(plus((e(i,j),{j*X:1}),(e(k,j),{j*Y:1}),(e(h,j),t[j]),-c[j]) for j in orders)
        return ideal(f,(1,1,70),32)
    raise ValueError(out)

def leading():
    """Leading triples and quadruples in the residue field."""
    def rem(a,b):
        while a and max(a)>=max(b):
            k=max(a)-max(b)
            a=plus(a,(-a[max(a)]*pow(b[max(b)],-1,p),{j+k:v for j,v in b.items()}))
        return a
    def gcd(a,b):
        while b:a,b=b,rem(a,b)
        return {j:v*pow(a[max(a)],-1,p)%p for j,v in a.items()}
    u=powers([one,x])
    for i,h in [(1,10),(2,6),(3,1)]:
        g={}
        for j in (7,11,13):g=gcd(g,plus(u[j],-e(i,j)))
        assert g==mul(plus(x,-pow(r(i),-2,p)),x if i==1 else one)
        a,b=[pow(root,k,p)*pow(r(i),-1,p)%p for k in (h,-h)]
        assert a!=b and (a+b-1)%p==0
        assert all((a**j+b**j-e(i,j))%p==0 for j in orders)
        from itertools import combinations
        assert any((a**(j-1)*b**(k-1)-a**(k-1)*b**(j-1))%p
                   for j,k in combinations([7,11,13] if i!=1 else [19,29],2))
    q=powers([{},x,y,z])
    assert q[7]=={2*X+Y:7,Y+Z:p-7}
    def subst(f):
        return plus(*({i%Z+2*(i//Z):v} for i,v in f.items()))
    assert subst(q[13])=={2*X+3*Y:13}
    print('Leading triples, exact lifts modulo p, and quadruple identities: PASS')

def bounds():
    import windows as w
    a=w.arb
    A,B,C,D,F,G,H,J=m=[w.val(w.r(i)) for i in range(1,9)]
    assert C+G<2*B+C<a('5.226')<a('5.230')<2*a('2.6155')
    assert a('2.617')+10*a('0.00001')<1+B
    assert a('5.230')-1+a('0.00001')<a('4.24')
    assert 2*B>G and B+G<5 and B+C<4 and C+G<2+G
    assert 2*a('2.418')+1>a('5.23') and 3+a('2.418')>a('5.23')
    assert 1+C+a('2.418')>a('5.23') and 2*B+a('2.418')>a('5.23')
    for h,d in [(7,4),(1,6)]:
        for j in [1]+list(orders):
            assert (w.r(2,j)*(w.z(h*j)+w.z(-h*j))-w.r(d,j))%w.mod==w.O
    for cut in (C+G,2*B+C):
        seen=[]
        for k in (3,4,5):
            for out in combinations_with_replacement(range(1,5),k):
                if out==(2,2,3):continue
                dif=sum(m[i-1] for i in out)-cut
                assert dif>0 or dif<0
                if dif<0:seen.append(out)
        assert set(seen)==set(CG)
    print('CG and BBC thresholds:',(C+G).str(12),(2*B+C).str(12))
    print('Threshold lists, cut margins and BB specializations: PASS')


def algebra():
    assert all(p%d for d in range(2,isqrt(p)+1))
    assert pow(root,60,p)==1 and all(pow(root,60//k,p)!=1 for k in (2,3,5))
    assert sum(c*pow(root,k,p) for k,c in bt.phi.items())%p==0
    for i in range(1,9):
        assert all(r(i,k) for k in (1,)+orders)
    for i,k in combinations_with_replacement(range(1,5),2):
        if i!=k:
            assert (e(i,7)-e(k,7))%p
            assert (e(i,11)**3*e(k,7)*e(k,13)**2-e(k,11)**3*e(i,7)*e(i,13)**2)%p
    print('Residue field, nonzero entries and differential ranks: PASS')
def run(target,outputs):
    P=sample(target)
    print('Target',target,'(M,N,c7) mod p',P[:2]+(P[2][7],),flush=True)
    jobs=set()
    for out in outputs:
        jobs.add(out)
        for rem in range(1,len(out)-1):
            if rem==1 or rem==2 or (rem==3 and len(out)==5):
                from itertools import combinations
                jobs.update(combinations(out,rem))
    for out in sorted(jobs,key=lambda k:(len(k),k)):
        print(''.join(bt.names[i] for i in out),*lower(out,P),flush=True)
    print('All bounded systems and lower escape tests: PASS')
CG=[(1,1,1),(1,1,2),(1,1,3),(1,1,4),(1,2,2),(1,2,3),(1,2,4),(1,3,3),(2,2,2),
    (1,1,1,1),(1,1,1,2),(1,1,1,3),(1,1,1,1,1)]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('checks require Python without -O')
    algebra()
    leading()
    bounds()
    run([(3,2),(6,1)],CG)
    run([(2,1),(2,2),(3,3)],CG)


