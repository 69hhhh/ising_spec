"""Exact finite identities used in form_factor.tex.  Python >= 3.10, SymPy.
No decimal tolerances.  None of the tests assumes access to the other volumes.
"""
from functools import lru_cache
from math import prod
from sympy import QQ

def check(ok, label):
    if not ok:
        raise ArithmeticError(label)

field = QQ.cyclotomic_field(60)
e, zero = field.one, field.zero
roots = tuple(field.unit**j for j in range(60))
def z(k):
    return roots[k % 60]
def times(seq):
    return prod(seq, start=e)

check(z(1)**60 == e and len(set(roots)) == 60, "root order")
w, r, s = z(10), z(20), z(6)
X, Y = (z(12), e, z(-12)), (s, z(-6))
a = z(-12)
C = z(22) + z(-22)
ds = tuple(z(k)-z(-k) for k in (2,12,20))
@lru_cache(None)
def B(x,y):
    return (x+y)*(x*x-C*x*y+y*y)
@lru_cache(None)
def D(j,x,y):
    return times(x*x-y*y+j*d*x*y for d in ds)
def d(j,t,T):
    return times(D(j,t,y) for y in T)
def b(t,T):
    return times(B(t,y) for y in T)
c = B(w,-e)/D(-1,e,r)
def R(t):
    return (times(t-z(k) for k in (20,28,30,32,40)) /
            times(t-z(k) for k in (26,34)))
def S(x):
    return D(1,x,e)/D(-1,x,e)

def identities():
    check(D(1,e,r)==zero and D(-1,e,r)!=zero and c!=zero, "overlap")
    check(D(1,a,e)==zero and D(-1,a,e)!=zero, "special value")
    check(sum(X,zero)==sum(Y,zero), "light cone")
    check(B(z(-10),-e)==B(w,-e), "opposite overlap")
    check(D(-1,e,z(-20))==zero and D(1,e,z(-20))==-D(-1,e,r), "K sign")
    for k in range(1,60,2):
        if k%3==0 or k%5==0:
            check(sum((z(k*h)-z(-k*h) for h in (2,12,20)),zero)==zero,
                  ("missing Fourier coefficient",k))
    # Homogeneous binary polynomials are checked with one argument set to 1.
    # Clearing denominators needs degree <= 22 for the R identities,
    # <= 30 for the 3-to-2 S identity and <= 18 for the rest.
    for i in range(2,33):
        t = i*e
        check(B(w,t)*B(r,t)==-D(-1,e,t), "D factorization")
        check(b(t,(w,z(-10)))==B(w*t,e)*B(z(-10)*t,e), "F F")
        check(S(t)==S(t*w)*S(t*z(-10)), "AA self")
        check(times(S(t*u) for u in X)==times(S(t*u) for u in Y), "AB")
        check(R(t)*b(t,X)==R(w*t)*R(z(-10)*t)*b(t,Y), "R F")
        check(-D(-1,a,t)==s**3*R(t)*R(t/s), "special K")
        for j in (-1,1):
            check(d(j,t,(w,z(-10)))==-B(e,t)*B(e,-t)*D(j,t,e), "F K")
            check(-d(j,t,X)==R(t)*R(-t)*d(j,t,Y), "R K")
    print("OK  polynomial identities and S shifts at 31 exact nodes over Q(zeta_60)")

def orders():
    def o(k):
        if k>60:
            return o(60-k)
        if k<0:
            return o(-k)+int(-k in (2,10,12,18,20,28))
        return int(k in (0,60))-int(k in (2,12,20,40,48,58))
    def h(k):
        return o(k)-int(k%60==30)
    for den,num,expected in (
        ((10,-10),(0,),{22:1,30:1,38:1}),
        ((30,0),(),{u:1 for u in (2,10,12,18,20,28)}),
        ((12,0,-12),(6,-6),{20:1,26:-1,28:1,30:1,32:1,34:-1,40:1})):
        for k in range(60):
            val = sum(h(u+k) for u in num)-sum(h(u+k) for u in den)
            check(val==expected.get(k,0), ("divisor",den,k,val))
    print("OK  three spectator quotients, 60 orders each")

# Values are pairs of coefficients in the basis 1,alpha.
@lru_cache(None)
def Q(T):
    n = len(T)
    if n==1:
        return e,zero
    if n==2:
        x,y = T
        return (x+y)*x*y, (x+y)*(x*x+x*y+y*y)
    t,L = T[0],T[1:]
    entries = [(-sum(L,zero),zero,(zero,zero))]
    for j,y in enumerate(L):
        W = L[:j]+L[j+1:]
        diff = d(1,y,W)-d(-1,y,W)
        entries.append((-y,(-1)**(n-3)*c*y**3*diff,Q(W)))
        for k in (-10,10):
            x = y*z(k)
            entries.append((x*z(k),x**3*b(x,W),Q((x,)+W)))
    nodes = tuple(row[0] for row in entries)
    check(len(set(nodes))==3*n-2,"interpolation collision")
    result = [zero,zero]
    for u,h,(p,q) in entries:
        L = times(t-v for v in nodes if v!=u)/times(u-v for v in nodes if v!=u)
        result[0] += L*h*p
        result[1] += L*h*q
    return tuple(result)

def evaluate(T,alpha):
    p,q = Q(T)
    return p+q*alpha

chains = ((0,), (6,-6), (1,-1), (5,3,-9), (2,0,-2),
          (5,3,1,-11), (3,1,-1,-3), (4,2,0,-2,-4))
def constants():
    m = [zero]+[sum((z(k) for k in T),zero) for T in chains]
    alpha = e/(e+m[3]*m[7])
    f = lambda T: evaluate(T,alpha)
    U = f(X)/f(Y)
    check(f((zero,2*e,3*e))==alpha*(6*e)**3*f((2*e,3*e)), "single cluster n=3")
    print("OK  initial cluster identity at (0,2,3)")
    check(U!=zero, "U")
    check(c*a**3*D(-1,a,z(12))*D(-1,a,e)==U**2*s**6*R(z(18)), "U squared")
    p,q = Q(X)
    v,h = Q(Y)
    check(p*h!=q*v and q!=U*h and q!=-U*h, "unique affine parameters")
    other = -(p+U*v)/(q+U*h)
    for value,ratio,sign in ((alpha,U,True),(other,-U,False)):
        check(evaluate(X,value)==ratio*evaluate(Y,value), "constant ratio")
        test = evaluate((e,)+X,value)-ratio*R(e)*evaluate((e,)+Y,value)
        check((test==zero)==sign, "extra test at 1")
    print("OK  U^2, two possible signs, exactly one parameter alpha=1/(1+m3*m7)")
    for j,T in enumerate(chains,1):
        check(m[j]==sum((z(-k) for k in T),zero),"rest frame")
        check(f(tuple(z(k) for k in T))!=zero,("zero numerator",j))
        for i in range(len(T)-1):
            check(T[i]-T[i+1] in (2,12), "chain edge")
            check(all(T[i]-k in (4,6,8,14,16) for k in T[i+2:]), "nonedge")
        print("OK  nonzero special value", j, T)
    print("Interpolation cache", Q.cache_info())

if __name__=="__main__":
    identities()
    orders()
    constants()
