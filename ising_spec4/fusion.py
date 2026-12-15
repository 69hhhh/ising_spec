"""Exact Ising fusion-channel calculation, not an operator convergence check."""
from sympy import QQ
K = QQ.cyclotomic_field(32)
w = K.unit   # exp(i pi/16)
o, u = K.zero, K.one
h = w**4 + w**28
labels = range(3)


def fuse(a, b):
    if a == b == 1:
        return (0, 2)
    return (abs(a-b),)


def F(a,b,c,d,e,f):
    if e not in fuse(a,b) or f not in fuse(b,c) or d not in fuse(e,c) or d not in fuse(a,f):
        return o
    if a == b == c == d == 1:
        return (-h if e == f == 2 else h)/2
    return -u if (a,b,c,d) in ((1,2,1,2),(2,1,2,1)) else u


def R(a,b,c):
    if not a or not b:
        return u
    if a == b == 1:
        return w**(30 if c == 0 else 6)
    return -u if a == b else w**24


def matrix(m,n):
    return [[o]*n for i in range(m)]


class Q:
    def __init__(self, dims):
        self.dims = tuple(dims)
        self.ar = {(k,s,t):matrix(self.dims[t], self.dims[s])
                   for k in range(2) for s in labels for t in fuse(1,s)}

    def shift(self,n):
        assert n % 2 == 0
        b = Q(self.dims)
        for (k,s,t), a in self.ar.items():
            b.ar[k,s,t] = scale(w**(((-1)**k*n//2) % 32), a)
        return b

    def __mul__(x,y):
        basis = [[(a,i,b,j) for a in labels for i in range(x.dims[a])
                  for b in labels for j in range(y.dims[b]) if d in fuse(a,b)] for d in labels]
        r = Q(map(len,basis))
        for (k,s,t), M in r.ar.items():
            for col,(a,i,b,j) in enumerate(basis[s]):
                for row,(A,I,B,J) in enumerate(basis[t]):
                    if (a,i)==(A,I) and B in fuse(1,b):
                        v = (sum((F(1,a,b,t,e,s)*R(1,a,e)*F(a,1,b,t,e,B)
                                  for e in fuse(1,a)),o) if k==0 else F(a,b,1,t,s,B))
                        M[row][col] += v*y.ar[k,b,B][J][j]
                    if (b,j)==(B,J) and A in fuse(1,a):
                        v = (F(1,a,b,t,A,s) if k==0 else
                             sum((F(a,b,1,t,s,e)*R(b,1,e)*F(a,1,b,t,A,e)
                                  for e in fuse(1,b)),o))
                        M[row][col] += v*x.ar[k,a,A][I][i]
        return r


def scale(v,a):
    return [[v*x for x in row] for row in a]


def mm(a,b):
    return [[sum((x*y for x,y in zip(r,c)),o) for c in zip(*b)] for r in a]


def eye(n):
    return [[u if i==j else o for j in range(n)] for i in range(n)]


def solve(rows,n):
    piv = {}
    for row in rows:
        for j in range(n):
            v = row[j]
            if not v:
                continue
            if j not in piv:
                piv[j] = [x/v for x in row]
                break
            row = [x-v*y for x,y in zip(row,piv[j])]
    for free in range(n):
        if free in piv:
            continue
        vec = [o]*n
        vec[free] = u
        for j in sorted(piv,reverse=True):
            vec[j] = -sum((v*x for v,x in zip(vec,piv[j])),o)
        yield vec


def hom(x,y):
    idx = [(s,i,j) for s in labels for i in range(y.dims[s]) for j in range(x.dims[s])]
    def rows():
        for (k,s,t), A in x.ar.items():
            B = y.ar[k,s,t]
            for i in range(y.dims[t]):
                for j in range(x.dims[s]):
                    yield [A[b][j] if r==t and i==a else -B[i][a] if r==s and j==b else o
                           for r,a,b in idx]
    for sol in solve(rows(),len(idx)):
        mats = [matrix(y.dims[s],x.dims[s]) for s in labels]
        for (s,i,j), val in zip(idx,sol):
            mats[s][i][j]=val
        yield mats


X=Q([1,1,0])
for a in X.ar.values():
    if a and a[0]:
        a[0][0]=u


def mono(x,y):
    (b,) = hom(x,y)
    for (k,s,t),A in x.ar.items():
        if x.dims[s] and y.dims[t]:
            lhs=mm(b[t], A) if x.dims[t] else matrix(y.dims[t],x.dims[s])
            assert lhs == mm(y.ar[k,s,t],b[s])
    for a in labels:
        assert not list(solve(b[a],x.dims[a]))
    return b


def quotient(x,y):
    b=mono(x,y)
    proj, section = [], []
    dims = [n-m for m,n in zip(x.dims,y.dims)]
    for a in labels:
        n,m = y.dims[a], dims[a]
        z=list(solve(list(zip(*b[a])),n))
        assert len(z)==m
        proj.append(z)
        if not m:
            section.append(matrix(n,0))
            continue
        cols=[]
        for unit in eye(m):
            aug=[row+[-v] for row,v in zip(z,unit)]
            v=next(r for r in solve(aug,n+1) if r[-1])
            cols.append([t/v[-1] for t in v[:-1]])
        section.append(list(zip(*cols)))
        assert mm(z,section[a])==eye(m)
    q=Q(dims)
    for (k,s,t),A in y.ar.items():
        if dims[s] and dims[t]:
            q.ar[k,s,t]=mm(mm(proj[t],A),section[s])
            assert mm(q.ar[k,s,t],proj[s])==mm(proj[t],A)
        elif dims[t] and y.dims[s]:
            assert mm(proj[t],A)==matrix(dims[t],y.dims[s])
    return q


Y=quotient(X,X.shift(-10)*X.shift(10))

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Do not disable Python assertions.")
    assert w**16 == -u and h*h == 2*u
    assert Y.dims == (1,1,1)
    print("X -> X[-10] X[10] -> Y on Ising multiplicity spaces PASS",Y.dims)
    Z=quotient(Y,Y.shift(-10)*Y.shift(10))
    target=X*Y.shift(16)
    assert Z.dims == target.dims == (2,3,2)
    mono(Z,target)
    print("Y -> Y[-10] Y[10] -> X Y[16] on Ising multiplicity spaces PASS",Z.dims)
    print("Intertwiners and ranks over Q(zeta_32), both actions. No analytic defect claims.")

