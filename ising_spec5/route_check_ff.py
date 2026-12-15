"""Exact cyclotomic, rational interval and threshold checks for the physical comparison."""
from itertools import combinations_with_replacement, product
from math import factorial
from functools import lru_cache
from fractions import Fraction as Q
from sympy import Matrix, Poly, Symbol, cyclotomic_poly, symbols, cancel, diff
from verify_ff import chains, z, zero, e, check
from mixed_check import vertices

I = ((),)+chains
routes = [(1,1,2,6,6),(1,1,3,1,1),(1,2,4,5,3),(1,3,5,2,1),
          (2,2,6,1,1),(1,5,7,3,1),(4,4,8,1,1)]
V = set(vertices())
mass = [sum((z(h) for h in J),zero) for J in I]
X = Symbol("X")
P = Poly(cyclotomic_poly(60, X),X)


def columns(L):
    return Matrix([[(Poly(X**(h % 60), X) % P).nth(k) for k in range(16)] for h in L])


@lru_cache(None)
def bounds(h):
    # For |h| <= 11, cosine is decreasing and the series is alternating.
    def partial(x, N):
        return sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(N+1))
    check(abs(h)<=11,"angle")
    return (partial(abs(h)*Q(314160,100000)/30, 7),
            partial(abs(h)*Q(314159,100000)/30, 8))


def budget(T, side):
    return sum(bounds(h)[side] for j in T for h in I[j])


def angles():
    check(columns([0,2,8,-12,16,-20])[:,[0,2,4,6,8,10]].det()==-1,"reverse minor")
    for h in (16,-20):
        t=-8 if h==16 else 4
        check(z(h)+mass[2]*z(t)==z(-2),"AB")
    check(z(8)+z(-12)==z(-2),"AA")
    for j,A,B,c,margin in ((4,200,199,5,2600),(5,261,199,2,5900),(5,200,298,2,5)):
        A,B=Q(A,100),Q(B,100)
        m0,m1=budget([j],0),budget([j],1)
        F=(B+m0-A)*bounds(c)[0]-1+B*(A-m1)
        check(F>Q(margin,10000) and m0+A-B>0,"disc")
        p=j-2
        check(B>1 and A-m1>-1 and budget([p],0)-m1>-B and budget([p],1)<A,"tips")
        print("disc",j,"lower bound in millionths",int(10**6*F))


def triple_tangent():
    u,h,x,y,w = symbols("u h x y w")
    def G(a,b):
        return a**7-7*a**6/b+14*a**5/b**2-7*a**4/b**3
    def row(r):
        return G(u+r,h+1/r)-r**7
    C=(h+1/y)**3*(h+1/w)**3
    check(cancel(row(y).subs({u:x,h:1/x})-x**7)==0, "seven powers")
    T=cancel(C*(row(y)-row(w))/(u*h-1))
    den=T.as_numer_denom()[1]
    check(not den.has(u,h), "polynomial division")
    F=x**4+x**2*y**2+x**2*w**2+y**4+y**2*w**2+w**4
    check(cancel((T-7*C*x*(y**2-w**2)*F).subs({u:x,h:1/x}))==0,"triple shell")
    check(cancel(diff(row(y),h).subs({u:x,h:1/x})-
                 7*x**2*y**2*(x**4+x**2*y**2+y**4))==0, "seventh derivative")
    print("Triple threshold identity and shell restriction passed")


def verify_routes():
    check(all(budget([j],1)<budget([j+1],0) for j in range(1,8)), "mass order")
    check(2*budget([4],1)<5, "all budgets below five")
    for a,p,j,u,v in routes:
        check((a,p,j,u,v,1) in V,"simple vertex")
        check(mass[a]*z(u)+mass[p]*z(-v)==mass[j],"fusion charges")
        check(mass[j]*(z(u)-z(-u))==mass[p]*(z(u+v)-z(-u-v)), "Jacobian p")
        check(mass[j]*(z(v)-z(-v))==mass[a]*(z(u+v)-z(-u-v)), "Jacobian a")
        if a!=p:
            check(mass[j]*(z(7*u)+z(-7*u)) !=
                  sum((z(7*h) for h in I[j]),zero)*(z(u)+z(-u)), "rank three")
        check(budget([j],1)<budget([a,p],0),"binding")
        count=0
        for r in range(2,5):
            for T in combinations_with_replacement(range(1,9),r):
                if T==(a,p):
                    continue
                check(budget(T,1)<budget([j],0) or budget(T,0)>budget([a,p],1),
                      ("budget overlap",j,T))
                count+=1
        print(f"{a}+{p}->{j}, angles {u}+{v}, excluded competing tables {count}")
    print("Reverse endpoint and all seven simple fusion budgets passed")


def extra_masses():
    # One mass >= 2, all remaining masses in {1,B,C}.
    # All rotations are modulo 60 and target total rapidity is zero.
    check(1-bounds(4)[1]>Q(66,1000) and 2*(1-bounds(3)[1])>Q(66,1000), "angle caps")
    check(2*(1-bounds(2)[1])>Q(27,1000), "two heavy cap")
    for a,p,j,u,v in routes:
        hi=budget([a,p],1)
        if j<=5:
            check(hi<3,"no room")
            continue
        check(hi-budget([j],0)<Q(66,1000),"gap")
        check(hi<4 or (j==8 and hi-budget([j],0)<Q(27,1000)), "two heavy case")
        hits=[]
        for r in (1,2):
            for T in combinations_with_replacement(range(1,4),r):
                if budget(T,0)+2>hi:
                    continue
                for H in product(range(-3,4),repeat=r):
                    for h in range(-2,3):
                        if h==0 and not any(H):
                            continue
                        if (2*(1-bounds(h)[1])+sum(budget([k],0)*(1-bounds(w)[1])
                             for k,w in zip(T,H))>hi-budget([j],0)):
                            continue
                        raw=lambda d: ((mass[j]-sum((mass[k]*z(d*w) for k,w in zip(T,H)),zero))
                                        *z(-d*h))
                        if raw(1)!=raw(-1):
                            continue
                        # Real part in the target frame determines the unknown mass.
                        lo=(budget([j],0)-sum(budget([k],1)*bounds(w)[1] for k,w in zip(T,H)))/bounds(h)[1]
                        up=(budget([j],1)-sum(budget([k],0)*bounds(w)[0] for k,w in zip(T,H)))/bounds(h)[0]
                        if up<2 or budget(T,0)+lo>hi:
                            continue
                        hits.append((T,H,h))
        expected={6:[],7:[((1,),(-3,),1),((1,),(3,),-1)],
                  8:[((1,1),(-1,1),0),((1,1),(1,-1),0)]}
        check(hits==expected[j],("unknown",j,hits))
        print("one unknown mass",j,hits)
    check((mass[7]-z(-3))*z(-1)==mass[5], "7 alternative")
    check(z(-1)+z(1)==mass[3] and mass[4]*(z(-1)+z(1))==mass[8],"8 alternative")
    print("Angular exclusions with extra masses passed")


if __name__=="__main__":
    triple_tangent()
    angles()
    verify_routes()
    extra_masses()
