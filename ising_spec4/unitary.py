"""Ising left and right arrows. Exact Q[z]/(z^32+1), then interval signs in the chosen embedding.
Requires sympy and python-flint 0.9.0. The checks concern the chiral algebra only.
"""
from pathlib import Path
import sys
from functools import lru_cache
from collections import deque

deps=Path(__file__).resolve().parent / 'tmp' / 'deps'
if deps.exists():
    sys.path.insert(0,str(deps))
from flint import fmpq_poly as P, fmpq, arb, acb, ctx
import fusion

z=P([0,1])
mod=z**32+1
o=P([])
u=P([1])
Z=[z**i%mod for i in range(64)]
ctx.prec=256
root=(arb.pi()*acb(0,1)/32).exp()
labels=range(3)
edges=[(0,1),(1,0),(1,2),(2,1)]
fuse=fusion.fuse


def embed(t):
    return P([fmpq(int(x.numerator),int(x.denominator))
              for v in reversed(t.to_list()) for x in (v,0)])%mod


@lru_cache(None)
def F(*args):
    return embed(fusion.F(*args))


@lru_cache(None)
def R(*args):
    return embed(fusion.R(*args))


def inv(x):
    g,s,t=x.xgcd(mod)
    assert g==u
    return s%mod


def conj(x):
    return P([x[0]]+[-x[j] for j in range(31,0,-1)])


def ball(x):
    a=acb(0)
    for c in reversed(x.coeffs()):
        a=a*root+acb(c)
    return a


def adj(M):
    return [[conj(t) for t in row] for row in zip(*M)]


def mat(n,m):
    return [[o]*m for _ in range(n)]


def eye(n):
    return [[u if i==j else o for j in range(n)] for i in range(n)]


def mul(A,B):
    return [[sum((x*y for x,y in zip(r,c) if x and y),o)%mod for c in zip(*B)] for r in A]


def mv(A,b):
    return [sum((x*y for x,y in zip(row,b) if x and y),o)%mod for row in A]


def addmul(r,c,v):
    return [x+(c*y)%mod if y else x for x,y in zip(r,v)]


def mulc(c,r):
    return [(x*c)%mod if x else o for x in r]


def echelon(rows,n):
    piv={}
    for row in rows:
        for j in range(n):
            if not row[j]:continue
            if j not in piv:
                piv[j]=mulc(inv(row[j]),row)
                break
            row=addmul(row,-row[j],piv[j])
    return piv


class Ch:
    def __init__(self,dims):
        self.d=tuple(dims)
        self.ar={(s,t):mat(self.d[t],self.d[s]) for s,t in edges}
        self.right={(s,t):mat(self.d[t],self.d[s]) for s,t in edges}

    def shift(self,n):
        y=Ch(self.d)
        for e,A in self.ar.items():
            y.ar[e]=[mulc(Z[n%64],row) for row in A]
            y.right[e]=[mulc(Z[(-n)%64],row) for row in self.right[e]]
        return y

    def adjoint(self):
        y=Ch(self.d)
        for s,t in edges:
            if self.d[s]*self.d[t]:
                y.ar[s,t]=adj(self.ar[t,s])
        return y

    def __mul__(x,y):
        basis=[[(a,i,b,j) for a in labels for i in range(x.d[a])
                for b in labels for j in range(y.d[b]) if d in fuse(a,b)] for d in labels]
        r=Ch(map(len,basis))
        for (s,t),M in r.ar.items():
            for col,(a,i,b,j) in enumerate(basis[s]):
                for row,(A,I,B,J) in enumerate(basis[t]):
                    if (a,i)==(A,I) and B in fuse(1,b):
                        v=sum((F(1,a,b,t,e,s)*R(1,a,e)*F(a,1,b,t,e,B)
                               for e in fuse(1,a)),o)
                        M[row][col]+=(v*y.ar[b,B][J][j])%mod
                        r.right[s,t][row][col]+=(F(a,b,1,t,s,B)*y.right[b,B][J][j])%mod
                    if (b,j)==(B,J) and A in fuse(1,a):
                        M[row][col]+=(F(1,a,b,t,A,s)*x.ar[a,A][I][i])%mod
                        v=sum((F(a,b,1,t,s,e)*R(b,1,e)*F(a,1,b,t,A,e)
                               for e in fuse(1,b)),o)
                        r.right[s,t][row][col]+=(v*x.right[a,A][I][i])%mod
        return r


def from_basic(x):
    y=Ch(x.dims)
    for e in edges:
        y.ar[e]=[[embed(t) for t in row] for row in x.ar[(0,)+e]]
        y.right[e]=[[embed(t) for t in row] for row in x.ar[(1,)+e]]
    return y


def mono(x,y):
    # Propagate one unknown column through the arrows of the cyclic source.
    # Dependent columns give constraints on the image of this vector.
    n=y.d[0]
    queue=deque([(0,eye(x.d[0])[0],eye(n))])
    basis=[{} for s in labels]
    equations=[]
    while queue:
        s,v,B=queue.popleft()
        for j in range(x.d[s]):
            if not v[j]:continue
            if j in basis[s]:
                w,C=basis[s][j]
                B=[addmul(r,-v[j],t) for r,t in zip(B,C)]
                v=addmul(v,-v[j],w)
                continue
            c=inv(v[j])
            v=mulc(c,v)
            B=[mulc(c,r) for r in B]
            basis[s][j]=v,B
            for t in fuse(1,s):
                queue.append((t,mv(x.ar[s,t],v),
                              mul(y.ar[s,t],B) if y.d[s] else mat(y.d[t],n)))
            break
        else:
            equations.extend(B)
    assert tuple(map(len,basis))==x.d
    piv=echelon(equations,n)
    assert len(piv)==n-1
    a=[u]*n
    for j in sorted(piv,reverse=True):
        a[j]=o
        a[j]=-mv([piv[j]],a)[0]
    J=[]
    for s in labels:
        cols=mat(x.d[s],y.d[s])
        for j in reversed(range(x.d[s])):
            v,M=basis[s][j]
            b=mv(M,a)
            for k in range(j+1,x.d[s]):
                b=addmul(b,-v[k],cols[k])
            cols[j]=b
        A=[list(t) for t in zip(*cols)] if cols else mat(y.d[s],0)
        assert len(echelon(A,x.d[s]))==x.d[s]
        J.append(A)
    for s,t in edges:
        rhs=mul(y.ar[s,t],J[s]) if y.d[s] else mat(y.d[t],x.d[s])
        lhs=mul(J[t],x.ar[s,t]) if x.d[t] else mat(y.d[t],x.d[s])
        assert lhs==rhs
    return J


def quotient(x,y):
    J=mono(x,y)
    proj,idx=[],[]
    q=Ch(n-m for n,m in zip(y.d,x.d))
    for s in labels:
        p=echelon([list(r) for r in zip(*J[s])],y.d[s])
        free=[j for j in range(y.d[s]) if j not in p]
        idx.append(free)
        A=[]
        for j in free:
            a=eye(y.d[s])[j]
            for k in sorted(p,reverse=True):
                a[k]=-mv([p[k]],a)[0]
            A.append(a)
        assert len(A)==q.d[s] and mul(A,J[s])==mat(q.d[s],x.d[s])
        proj.append(A)
    for s,t in edges:
        W=mul(proj[t],y.ar[s,t])
        q.ar[s,t]=[[row[j] for j in idx[s]] for row in W]
        assert mul(q.ar[s,t],proj[s])==W
        W=mul(proj[t],y.right[s,t])
        q.right[s,t]=[[row[j] for j in idx[s]] for row in W]
        assert mul(q.right[s,t],proj[s])==W
        lhs=mul(J[t],x.right[s,t]) if x.d[t] else mat(y.d[t],x.d[s])
        rhs=mul(y.right[s,t],J[s]) if y.d[s] else mat(y.d[t],x.d[s])
        assert lhs==rhs
    return q


def positive(name,x):
    G=mono(x,x.adjoint())
    c=inv(G[0][0][0])
    metric=[[mulc(c,row) for row in M] for M in G]
    for s,t in edges:
        if x.d[s]*x.d[t]:
            assert mul(metric[t],x.ar[s,t])==mul(adj(x.ar[t,s]),metric[s])
            assert mul(metric[t],x.right[s,t])==mul(adj(x.right[t,s]),metric[s])
    signs=[]
    for M in metric:
        assert adj(M)==M
        k=0
        while M:
            b=ball(M[0][0])
            assert b.real>0
            a=inv(M[0][0])
            M=[addmul(row[1:],(-a*row[0])%mod,M[0][1:]) for row in M[1:]]
            k+=1
        signs.append(k)
    assert tuple(signs)==x.d
    print("T%d"%name,"dimensions",x.d,"arrows, ranks, adjoints, positive pivots PASS",flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Do not disable Python assertions.")
    assert Z[32]==-u
    X=from_basic(fusion.X)
    Y=from_basic(fusion.Y)
    I=Ch((1,0,0))
    seq={1:X,2:Y.shift(16)}
    m,n=I,X
    for j,label in enumerate([3,5,7,8],2):
        m,n=n,quotient(m.shift(-2),X.shift(j-1)*n.shift(-1))
        seq[label]=n
    seq[4]=quotient(X.shift(9),Y.shift(19)*X.shift(-37))
    seq[6]=quotient(I,seq[2].shift(1)*seq[2].shift(-1))
    for label in range(1,9):
        positive(label,seq[label])

    for shift in range(1,20,2):
        x,y=X.shift(shift)*X,X*X.shift(shift)
        j=mono(x,y)
        assert x.d==y.d==(2,2,1)
        for s,t in edges:
            assert mul(j[t],x.right[s,t])==mul(y.right[s,t],j[s])
    print("10 regular specializations, both arrows: generic interchange PASS")
    print("Both arrows in every quotient and adjoint test. No analytic sewing tested.")

