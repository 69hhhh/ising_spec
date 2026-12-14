"""Exact algebra for ising_e8.tex.  Python >= 3.10.

python check_e8.py               standard library only, one modular certificate
python check_e8.py --exact       also verify over Q(zeta_60) using SymPy
No floating-point decisions. The hypotheses on the continuum model are NOT tested.
"""
import argparse
from functools import lru_cache
from math import prod

# Imaginary rapidity shifts in units i*pi/30, in decreasing order.
STRINGS = ((), (0,), (6, -6), (1, -1), (5, 3, -9), (2, 0, -2),
           (5, 3, 1, -11), (3, 1, -1, -3), (4, 2, 0, -2, -4))
# New lightest constituent, previous string, shift of previous string.
STEPS = {2:(6,1,-6), 3:(1,1,-1), 4:(5,2,-3), 5:(2,3,-1),
         6:(5,4,-2), 7:(3,5,-1), 8:(4,7,-1)}
EDGES = [(1,3),(3,5),(5,7),(7,8),(8,6),(6,2),(8,4)]


def need(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check_fusion_constraints():
    # Both sides after clearing denominators have degree at most 2*n.
    # Equality at 2*n+1 distinct nonzero rationals is a polynomial proof.
    from fractions import Fraction

    def D(n,x):
        prev,cur = 2,x
        for _ in range(1,n):
            prev,cur = cur,x*cur-prev
        return cur

    for n,k in [(7,1),(11,2)]:
        for h in range(1,2*n+2):
            b = Fraction(h)
            F = (b*b-b-1)*(b*b+b-1)*(b**4-4*b*b+1)
            need((1-D(n,b)*D(n,1/b))*b**(n-1) == n*(b*b-1)**2*F**k,
                 "Chebyshev identity")

    # Pole order (positive for poles) and sign just to the right in angle.
    # [r] at i*(k+epsilon)*pi/30 is negative iff
    # |sin((k+epsilon)*pi/30)| < sin(r*pi/30) for r=2,10,12.
    def order_and_sign(I,u):
        order,sign = 0,1
        for j in I:
            a = (u-j) % 60
            for r in (2,10,12):
                order += int(a in (r,30-r))-int(a in (30+r,60-r))
                if a % 30 < r or a % 30 >= 30-r:
                    sign = -sign
        return order,sign

    for j,(d,k,s) in STEPS.items():
        I = STRINGS[k]
        positive = [u for u in range(1,15) if order_and_sign(I,u) == (1,1)]
        need(d-s in positive, "wrong residue sign")
        if j != 2:
            need(positive[0] == d-s, "not the first positive simple pole")
    print("Chebyshev identities n=7,11 and acute-angle pole signs verified.")


def check_divisors():
    def order(k):
        # Order of M at theta = k*i*pi/30. Only -30 <= k <= 90 needed.
        if k > 60:
            return order(60-k)
        if k < 0:
            return order(-k) + int(-k in (2,10,12,18,20,28))
        return int(k in (0,60))-int(k in (2,12,20,40,48,58))

    rs, rk = [], []
    for k in range(60):
        s = int(k in (20,40))-int(k == 30)+order(k)-order(k+10)-order(k-10)
        t = int(k in (0,30))-order(k)-order(k+30)
        if s:
            rs.append((k,s))
        if t:
            rk.append((k,t))
    need(rs == [(k,1) for k in (22,30,38)], "self divisor")
    need(rk == [(k,1) for k in (2,10,12,18,20,28)], "kinematic divisor")
    for j,(r,k,s) in STEPS.items():
        x = STRINGS[j]
        need(x == (r,)+tuple(a+s for a in STRINGS[k]), "fusion order")
        need(r-x[1] in (2,12), "missing simple edge")
        need(all(r-t in (4,6,8,14,16) for t in x[2:]), "extra singularity")
    print("Pair divisors and all seven ordered fusion chains verified.")


def run(exact=False, p=601, root=pow(7,10,601)):
    if exact:
        from sympy import QQ
        field = QQ.cyclotomic_field(60)
        z, one = field.unit, field.one
        def red(x):
            return x
        def inv(x):
            need(bool(x), "zero field denominator")
            return one/x
    else:
        z, one = root, 1
        def red(x):
            return x % p
        def inv(x):
            need(bool(x % p), f"singular reduction mod {p}")
            return pow(x % p, -1, p)

    zero = red(one-one)
    roots = [one]
    for i in range(1,61):
        roots.append(red(roots[-1]*z))
    need(roots[60] == one and len({str(v) for v in roots[:60]}) == 60,
         "not a primitive root")
    def q(k):
        return roots[k % 60]
    need(red(q(16)+q(14)-q(10)-q(8)-q(6)+q(2)+one) == zero, "Phi_60")
    def mul(xs):
        return red(prod(xs, start=one))
    def string(indices):
        return tuple(q(k) for k in indices)

    masses = [red(sum(string(I), zero)) for I in STRINGS]
    def cosine(k):
        return red(q(k)+q(-k))
    b = cosine(6)
    table = (one,b,cosine(1),b*cosine(7),b*cosine(4),b*cosine(1),
             b*b*cosine(7),b*b*cosine(4))
    need([red(x) for x in table] == masses[1:], "first-page mass formulas")
    for j in range(1,9):
        need(masses[j] == red(sum(string(-u for u in STRINGS[j]), zero)), "P+ != P-")
        adjacent = [masses[r+s-j] for r,s in EDGES if j in (r,s)]
        need(red((q(1)+q(-1))*masses[j]-sum(adjacent,zero)) == zero, "E8 graph")
    need(red(masses[2]**2-masses[2]-one) == zero, "golden ratio")
    C = red(q(22)+q(-22))
    ds = tuple(red(q(i)-q(-i)) for i in (2,12,20))

    @lru_cache(None)
    def B(x,y):
        return red((x+y)*(x*x-C*x*y+y*y))

    @lru_cache(None)
    def D(sign,x,y):
        return mul(x*x-y*y+sign*d*x*y for d in ds)

    c = red(B(q(10),-one)*inv(D(-1,one,q(20))))
    # A pair (a,b) denotes a+b*alpha. All interpolations are linear.
    @lru_cache(None)
    def Q(X):
        n = len(X)
        if n == 1:
            return (one, zero)
        if n == 2:
            x,y = X
            return red((x+y)*x*y), red((x+y)*(x*x+x*y+y*y))
        t,Y = X[0],X[1:]
        nodes, vals = [red(-sum(Y, zero))], [(zero,zero)]  # trace Ward zero
        for j,y in enumerate(Y):
            W = Y[:j]+Y[j+1:]
            d = mul(D(1,y,w) for w in W)-mul(D(-1,y,w) for w in W)
            h = red((-1)**(n-3)*c*y**3*d)
            nodes.append(red(-y))
            vals.append(tuple(red(h*r) for r in Q(W)))
            for k in (10,-10):
                x = red(y*q(k))
                h = red(x**3*mul(B(x,w) for w in W))
                nodes.append(red(y*q(2*k)))
                vals.append(tuple(red(h*r) for r in Q((x,)+W)))
        need(len(nodes) == 3*(n-1)+1, "degree")
        a,b = zero,zero
        for i,u in enumerate(nodes):
            rest = nodes[:i]+nodes[i+1:]
            L = red(mul(t-r for r in rest)*inv(mul(u-r for r in rest)))
            a,b = red(a+vals[i][0]*L),red(b+vals[i][1]*L)
        return a,b

    def poly_product(args):
        f = [one]
        for a,b in args:
            f = [red(a*x+b*y) for x,y in zip(f+[zero],[zero]+f)]
        return f

    def evaluate(f,t):
        v = zero
        for x in reversed(f):
            v = red(v*t+x)
        return v

    def monic_gcd(f,g):
        while g:
            while len(f) >= len(g):
                t = red(f[-1]*inv(g[-1]))
                k = len(f)-len(g)
                for i,x in enumerate(g):
                    f[k+i] = red(f[k+i]-x*t)
                while f and f[-1] == zero:
                    f.pop()
            f,g = g,f
        return [red(x*inv(f[-1])) for x in f]

    X,Y = string((12,0,-12)), string((6,-6))
    def cross(r,s):
        u,v = (one*r,),(one*s,)
        # Two and zero spectators on one side, one and one on the other.
        left = poly_product(map(Q,(X+u+v,X,Y+u,Y+v)))
        right = poly_product(map(Q,(Y+u+v,Y,X+u,X+v)))
        return [red(x-y) for x,y in zip(left,right)]

    A,T = cross(2,3), cross(3,4)
    need(A[4] != zero and T[4] != zero, "degree drop")
    alpha = inv(red(one+masses[3]*masses[7]))
    need(monic_gcd(A[:],T[:]) == [red(-alpha),one], "gcd")
    if exact:
        print("Q(zeta_60): P23 and P34 have monic gcd a-1/(1+r3*r7).")
    else:
        print(f"F_{p}, z={root}: P23={A}, P34={T} (ascending), alpha={alpha}")
        print("j:    L(0)  L'   excluded_a   P23(excluded_a)   L(alpha)")
    for j in range(1,9):
        a,b = Q(string(STRINGS[j]))
        value = red(a+b*alpha)
        need(value != zero, f"vanishing numerator at {j}")
        if j == 1:
            continue
        bad = red(-a*inv(b))
        obstruction = evaluate(A,bad)
        need(obstruction != zero, f"P23 does not exclude cancellation at {j}")
        if not exact:
            print(f"{j}: {a:6d} {b:5d} {bad:9d} {obstruction:16d} {value:15d}")
    print("All eight conditional numerators nonzero.", Q.cache_info())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact", action="store_true", help="also use SymPy cyclotomic arithmetic")
    args = parser.parse_args()
    check_fusion_constraints()
    check_divisors()
    run()
    if args.exact:
        run(exact=True)
