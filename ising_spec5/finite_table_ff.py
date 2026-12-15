"""Certificates for the sixteen-spin filters. Finite-field ranks lift to Q(zeta_60)."""
from itertools import product, combinations_with_replacement as tables
from sympy import isprime, symbols, Poly
from route_check_ff import budget, I as source_chains

p=1000003
while p%60!=1 or not isprime(p):
    p+=1
z=next(i for i in range(2,p) if pow(i,60,p)==1 and all(pow(i,k,p)!=1 for k in (12,20,30)))
S=(1,7,11,13,17,19,23,29)
spins=tuple(sorted(S+tuple(-s for s in S)))
I=((),(0,), (6,-6), (1,-1), (5,3,-9), (2,0,-2),
   (5,3,1,-11), (3,1,-1,-3), (4,2,0,-2,-4))

def mass(i,s):
    return sum(pow(z,s*h,p) for h in I[i])%p

def vector(T,s):
    return sum(mass(i,s)*pow(x,s,p) for i,x in T)%p

def rank(A):
    b={}
    for e in A:
        e=[v%p for v in e]
        for i in range(len(e)):
            x=e[i]
            if x:
                if i not in b:
                    y=pow(x,-1,p)
                    b[i]=[(k*y)%p for k in e]
                    break
                e=[(k-x*v)%p for k,v in zip(e,b[i])]
    return len(b)

def monomials(d):
    return [(a,b) for a in range(d+1) for b in range(d+1-a)]

def powers(vals,s):
    """Power sum for a quartic, e_1=P, e_2=u, e_3=Qv, e_4=v."""
    a=vals[1]
    b=vals[-1]
    if s<0:
        a,b=b,a
    steps=((1,(0,0),a),(2,(1,0),-1),(3,(0,1),b),(4,(0,1),-1))
    w=[{} for _ in range(abs(s)+1)]
    for t in range(1,abs(s)+1):
        for j,(du,dv),c in steps:
            if t<j: continue
            old=w[t-j] if t>j else {(0,0):t}
            for (i,k),x in old.items():
                q=(i+du,k+dv)
                w[t][q]=(w[t].get(q,0)+c*x)%p
    f=w[-1]
    f[0,0]=(f.get((0,0),0)-vals[s])%p
    d=abs(s)//2
    assert all(i+j<=d for i,j in f)
    if s<0:
        f={(i,d-i-j):x for (i,j),x in f.items()}
    return d,f

def test(T,ss,D):
    h={s:vector(T,s) for s in spins}
    cols=monomials(D)
    A=[]
    for s in ss:
        d,f=powers(h,s)
        for u,v in monomials(D-d):
            A.append([f.get((i-u,k-v),0) for i,k in cols])
    return rank(A),len(cols)




x,w=symbols('x w')

def poly(expr):
    return {a:int(b)%p for a,b in Poly(expr,x,w,modulus=p).terms() if b}

def full(fs,D,H=None):
    def cols(M,N):
        return monomials(M) if N is None else list(product(range(M+1),range(N+1)))
    cc=cols(D,H)
    A=[]
    for expr,d,h in fs:
        f=poly(expr)
        assert all(i+j<=d if H is None else i<=d and j<=h for i,j in f)
        for a,b in cols(D-d,None if H is None else H-h):
            A.append([f.get((i-a,k-b),0) for i,k in cc])
    return rank(A),len(cc)

def powers_n(e,n):
    v=[len(e)]
    for j in range(1,n+1):
        v.append((0*x+sum((-1)**(k-1)*e[k-1]*(j if j==k else v[j-k])
                     for k in range(1,min(j,len(e))+1))).expand())
    return v[-1]

def witness(T,L):
    P,Q=vector(T,1),vector(T,-1)
    def M(a): return mass(a,1)
    def h(k): return vector(T,k)
    if L==(1,1,1,1):
        return test(T,(7,-7,11),9)
    if L==(1,1,1):
        return full([(powers_n((P,Q*x,x),k)-h(k),k//2,0) for k in (7,11)],7,0)
    if len(L)==2:
        a,b=L
        v=P-M(a)*x
        return full([(M(a)*v+M(b)**2*x-Q*x*v,2,0),
                     (mass(a,7)*x**7+mass(b,7)*pow(M(b),-7,p)*v**7-h(7),7,0)],8,0)
    if len(L)==3 and len(set(L))==3:
        a,b,c=L
        v=P-M(a)*x-M(b)*w
        return full([(M(a)*w*v+M(b)*x*v+M(c)**2*x*w-Q*x*w*v,3,0)]+
                    [(mass(a,k)*x**k+mass(b,k)*w**k+mass(c,k)*pow(M(c),-k,p)*v**k-h(k),k,0)
                     for k in (7,11)],19)
    a=next(i for i in L if L.count(i)>1)
    b=next(i for i in L if L.count(i)==1)
    n=L.count(a)
    assert n in (2,3) and len(L)==n+1
    def scaled(z): return z*pow(M(a),-1,p)
    def e(A,B):
        u=scaled(A-M(b)*x)
        return (u,w) if n==2 else (u,scaled(B*x-M(b))*w,x*w)
    def F(k):
        m=abs(k)
        v=mass(a,k)*powers_n(e(P,Q) if k>0 else e(Q,P),m)+mass(b,k)*x**m-h(k)
        if k>0: return v
        return sum(c*x**(m-i)*w**(m//2-j) for (i,j),c in poly(v).items())
    fs=[(F(k),abs(k),abs(k)//2) for k in (7,-7,11,-11)]
    if n==2:
        fs.append(((Q*x-M(b))*w-x*(P-M(b)*x),2,1))
    return full(fs,21,10)

def run():
    if not __debug__:
        raise RuntimeError("Use the standard interpreter to enable certificate checks")
    assert I==source_chains and p==1000081 and z==24643
    assert all(mass(i,s)!=0 for i in range(1,9) for s in spins)
    print("prime and primitive root",p,z)
    assert budget([4,1,1],1)<budget([8],0)
    for L in [(1,2),(1,4),(1,1,4)]:
        r=len(L)
        assert budget(L,1)<budget([6]+[1]*(r-1),0)
        if 4 in L:
            assert budget(L,1)<min(budget([1]*r+[2],0),r+2)
        else:
            assert budget(L,1)<3
    for j,count in ((6,4),(7,8),(8,20)):
        hits=0
        for n in range(2,5):
            for L in tables(range(1,j),n):
                if budget(L,0)>budget([j],1): continue
                assert budget(L,1)<budget([j],0)
                r,N=witness([(j,1)],L)
                assert r==N,(j,L,r,N)
                print(j,L,"full rank",N)
                hits+=1
        assert hits==count,(j,hits,count)
    assert witness([(1,2),(1,3),(4,1)],(1,1,1,1))==(55,55)
    print("AA4 vs AAAA full rank 55")
    assert budget([1,5],1)<4 and budget([2,2],1)<4
    assert budget([1,2,2],1)<min(budget([1,1,1,2],0),5)
    assert budget([1,1,2],1)<4 and budget([1,1,1,2],1)<5
    for T in ([(1,2),(5,1)], [(1,2),(2,1),(2,3)], [(2,1),(2,3)]):
        L=(1,)*(len(T)+1)
        r,N=witness(T,L)
        assert r==N,(T,L,r,N)
        print(T,L,"full rank",N)
    print("All 32 single-shell exclusions and four mixed filters passed")

if __name__=='__main__':
    run()

