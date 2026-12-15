"""Projective fibre bounds for eight spins, using arithmetic in F_p only."""
from itertools import combinations
from functools import reduce
import sympy as sp

p=1000081
z=24643
spins=(-13,-11,-7,-1,1,7,11,13)
E=[(s+13)//2 for s in spins]
assert sp.isprime(p) and pow(z,60,p)==1 and all(pow(z,k,p)!=1 for k in (12,20,30))


def determinant(a):
    # Rows are copied by the caller or freshly produced.
    t=1
    n=len(a)
    for j in range(n):
        i=next((i for i in range(j,n) if a[i][j]%p), None)
        if i is None:
            return 0
        if i!=j:
            a[i],a[j]=a[j],a[i]
            t=-t
        t=t*a[j][j]%p
        inv=pow(a[j][j],-1,p)
        for i in range(j+1,n):
            c=a[i][j]*inv%p
            if c:
                for k in range(j+1,n):
                    a[i][k]=(a[i][k]-c*a[j][k])%p
    return t%p


def gcd(a,b):
    # Polynomials have low coefficient first.
    a,b=list(a),list(b)
    while b and not b[-1]:
        b.pop()
    while b:
        inv=pow(b[-1],-1,p)
        while len(a)>=len(b):
            i=len(a)-len(b)
            c=a[-1]*inv%p
            for j,k in enumerate(b):
                a[i+j]=(a[i+j]-c*k)%p
            a.pop()
        while a and not a[-1]:
            a.pop()
        a,b=b,a
    return a


def interpolate(values):
    # Newton interpolation at 0,1,... using forward differences.
    y=values[:]
    f=[0]*len(y)
    b=[1]
    for i in range(len(f)):
        for j,c in enumerate(b):
            f[j]=(f[j]+c*y[0])%p
        y=[(v-u)%p for u,v in zip(y,y[1:])]
        inv=pow(i+1,-1,p)
        b=[(r-i*q)*inv%p for r,q in zip([0]+b,b+[0])]
    return f


def basis(m):
    X=sp.symbols('X')
    points=list(range(2,2+m))
    V=sp.Matrix([[t**e for e in E] for t in points])
    minor=int(V[:,:m].det())%p
    assert minor
    g=[]
    D=sp.Poly(sp.prod(X-t for t in points),X,domain='QQ')
    for col in V.nullspace():
        f=sp.Poly(sum(c*X**e for e,c in zip(E,col)),X,domain='QQ')
        q=f.exquo(D)
        g.append([int(q.nth(j).p)*pow(int(q.nth(j).q),-1,p)%p
                  for j in range(14-m)])
    return minor,g


def bezout(g,h):
    # Coefficients in T (rows) and alpha (columns) of
    # (g(T)h(alpha)-h(T)g(alpha))/(T-alpha).
    d=len(g)-1
    b=[[0]*d for _ in range(d)]
    for i in range(d+1):
        for j in range(i):
            c=(g[i]*h[j]-h[i]*g[j])%p
            for k in range(i-j):
                b[i-1-k][j+k]=(b[i-1-k][j+k]+c)%p
    return b


def two_jets(m):
    X=sp.symbols('X')
    V=sp.Matrix([[t**e for e in E] for t in range(2,2+m)]+
                [[e*t**e for e in E] for t in range(2,2+m)])
    minor=int(V[:,:2*m].det())%p
    assert minor
    D=sp.Poly(sp.prod((X-t)**2 for t in range(2,2+m)),X,domain='QQ')
    W=[]
    for v in V.nullspace():
        f=sp.Poly(sum(c*X**e for e,c in zip(E,v)),X,domain='QQ')
        den,g=f.exquo(D).clear_denoms(convert=True)
        assert int(den)%p
        W.append(g.set_modulus(p))
    wronskians=[a*b.diff()-b*a.diff() for a,b in combinations(W,2)]
    maxdeg=max(f.degree() for f in wronskians)
    assert maxdeg==24-4*m and reduce(sp.gcd,wronskians).degree()==0
    print(f"m={m}, minor={minor}, Wronskian maximum degree={maxdeg}, gcd=1")


def certificate(m):
    minor,g=basis(m)
    l=12-m
    r=2*l-m+2
    # Matrix A(alpha) with columns representing T^k H_ij.
    cols=[]
    for f,h in combinations(g,2):
        b=bezout(f,h)
        for k in range(l):
            cols.append([[0]*(l+1)]*k+b+[[0]*(l+1)]*(l-1-k))
    # Compress on the left and right by fixed integer matrices.
    # Any one nonzero compressed determinant proves rank >= r.
    state=43+m
    def entry():
        nonlocal state
        state=state*48271%2147483647
        return state%p
    common=[]
    lead=[]
    for _ in range(8):
        L=[[entry() for i in range(2*l)] for j in range(r)]
        R=[[entry() for j in range(r)] for k in cols]
        coeff=[]
        for k in range(l+1):
            B=[[sum(w[i]*col[i][k] for i in range(2*l))%p for col in cols] for w in L]
            coeff.append([sum(a*b for a,b in zip(row,right))%p
                          for row in B for right in zip(*R)])
        def evaluate(x):
            arr=coeff[-1][:]
            for v in coeff[-2::-1]:
                arr=[(a*x+b)%p for a,b in zip(arr,v)]
            return determinant([arr[i*r:(i+1)*r] for i in range(r)])
        P=interpolate([evaluate(x) for x in range(l*r+1)])
        assert P[-1]==determinant([coeff[-1][i*r:(i+1)*r] for i in range(r)])
        lead.append(P[-1])
        common=gcd(P,common)
        if len(common)==1 and any(lead):
            break
    assert len(common)==1 and any(lead)
    print(f"m={m}, minor={minor}, A={2*l}x{len(cols)}, rank>={r}, "
          f"det degree<={l*r}, leaders={lead}, gcd=1")


if __name__=='__main__':
    print("p =",p,"z =",z,"exponents",E)
    angles=(0,2,8,-12,16,-20)
    for S in combinations(spins,6):
        val=determinant([[pow(z,s*h,p) for h in angles] for s in S])
        if val:
            print("Reverse comparison, spins",S,"det =",val)
            break
    assert val
    two_jets(1)
    two_jets(2)
    for m in range(3,6):
        certificate(m)
    print("Eight-spin certificate for two through six legs passed.")
