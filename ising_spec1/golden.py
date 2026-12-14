"""Finite exact checks for golden.tex. No high-level joint Gram data needed."""
from fractions import Fraction as F
from functools import cache
from math import comb, factorial
import json
from pathlib import Path
import sympy as sy


def check(condition):
    if not condition:
        raise ArithmeticError("golden.tex comparison failed")


def add(out, terms, coeff=1, prefix=()):
    for word, value in terms.items():
        if value and coeff:
            k = prefix + word
            out[k] = out.get(k, 0) + value * coeff


# An unsorted tuple denotes L_{-p_1} ... L_{-p_n} on the NS vacuum.
@cache
def mode(k, word):
    if k < 0:
        return {(-k,) + word: F(1)}
    if not word:
        return {}
    p, rest = word[0], word[1:]
    out = {}
    add(out, mode(k, rest), prefix=(p,))
    add(out, mode(k-p, rest), k+p)
    if p == k:
        add(out, {rest: F(k**3-k, 24)})
    return {v: t for v, t in out.items() if t}


def apply_mode(k, vector):
    out = {}
    for word, coeff in vector.items():
        add(out, mode(k, word), coeff)
    return {v: t for v, t in out.items() if t}


def inner(v, w):
    ans = F(0)
    for word, coeff in v.items():
        u = w
        for p in word:
            u = apply_mode(p, u)
        ans += coeff * u.get((), 0)
    return ans


def level14():
    raw = json.loads(Path('../ising_spec/ising_currents_certificate.json').read_text())
    W = [{(1,)*12 + (2,): F(1)}]
    for s in (7, 11):
        J = {tuple(w): F(a) for a, w in raw['certificates'][str(s)]['J']}
        V = {}
        for k in range(-1, s+2):
            add(V, apply_mode(k, J), F((-1)**(k+1), 2**s*factorial(k+1)),
                (1,)*(12-s+k+1))
        check(all(sum(w) == 14 for w in V))
        W.append(V)
    G = [[F(0) for j in W] for i in W]
    for l in range(15):
        for i in range(3):
            for j in range(3):
                G[i][j] += inner(W[i], W[j]) / factorial(l)**2
        W = [apply_mode(1, v) for v in W]
    G = [[c / G[0][0] for c in row] for row in G]
    check(all(G[i][j] == G[j][i] for i in range(3) for j in range(3)))
    check(G[0][1] == F(15773,23040))
    check(G[1][1] == F(25107941039,50606899200))
    check(G[0][2] == -F(566076419,1107025920))
    check(G[2][2] == F(601340446278217379,2174937160325529600))
    for i in (1,2):
        c2 = G[0][i]**2 / G[i][i]
        print("level 14 spin", 4*i+3, "G0i, Gii, squared overlap", G[0][i], G[i][i], c2)
        check(c2 > F(".94"))
    check(F(".02056") * F(675*81,8) / F("5.33658")**3 > F(".92"))


def hardy():
    # Strictly rational bounds with z0 <= .01446, |O(z0)|^2 >= .588.
    t = F(".01446")
    for r, b in zip(("1","1.6083","1.9778","2.396"),(".02485",".10324",".19364",".41093")):
        # Z((r/2.6213)^2) > (b+t)/(1+bt), using the increasing inverse map.
        z = (F(b)+t)/(1+F(b)*t)
        check(0 < z < 1 and 4*z/(1+z)**2 < (F(r)/F("2.6213"))**2)
    K = t*t * F(".000329")/F(".588")/(1-t*t)
    for l, bound in [(F(".10324")*F(".19364")*F(".41093"),".0417"),
                     (F(".02485")*F(".19364"),".0712")]:
        check(K < (l*F(bound))**2)
        print("Hardy upper bound <", bound)


def algebra():
    u,x,y,t = sy.symbols("u x y t")
    R = sy.Rational
    def cheb(j,z):
        return 2*sy.chebyshevt(j,z/2)
    identity = (cheb(7,u)*cheb(7,1/u)-1)*u**6
    check(sy.expand(identity+7*(u**2-1)**2*(u**4-3*u**2+1)*(u**4-4*u**2+1)) == 0)
    ell = (x-y)**2-2*x-y+1
    m = (x-1)**2-x*y
    fac = (x-1)*(x-y)*ell*m
    def poly(j,a,b):
        return sum((-1)**k*comb(j-1-k,k)*a**(j-1-2*k)*b**k for k in range((j+1)//2))
    def fg(j):
        return poly(j,y+1-x,y),poly(j,y-1+x,x*y)
    # Enclose the last spin-7 root in the original, non-interchanged coordinates.
    def bernstein(expr,x0,x1):
        p = sy.Poly(expr.subs(x,x0+t*(x1-x0)),t)
        n = p.degree()
        return [sum(R(comb(i,k),comb(n,k))*p.nth(k) for k in range(i+1))
                for i in range(n+1)]
    low,high = R("1.6083"),R("1.6213")
    f,g = fg(7)
    for v,sign,minimal in [("2.396",-1,4),("2.409",1,6)]:
        for k in (R(".0212850"),R(".02128745")):
            check(min(bernstein(sign*(f+k*g).subs(y,R(v)**2),low**2,high**2))>minimal)
    # D-pole compatibility in interchanged coordinates.
    polynomials = []
    for j in (7,11):
        f,g = fg(j)
        c = sy.Poly(cheb(j,t),t)
        b = sum(c.nth(i)*x**((j-i)//2) for i in range(1,j+1,2))
        d = sy.cancel((g-b*f)/(j*fac))
        check(sy.denom(d) == 1)
        polynomials.append(d)
    quartic = x**4-8*x**3+14*x**2-7*x+1
    res = sy.resultant(*polynomials,y)
    check(sy.expand(res-(x-1)**6*(x**2-3*x+1)**2*quartic**2)==0)
    print("resultant",sy.factor(res))
    x0,x1 = 1/high**2,1/low**2
    y0,y1 = (R("2.396")/high)**2,(R("2.409")/low)**2
    check(0 < x0 < x1 < 1 < y0 < y1)
    check((y0-x1)**2 - 2*x1-y1+1 > 1)
    check(x0*y0-(x0-1)**2 > R(".4"))
    check(min(bernstein(-quartic,x0,x1)) > R(".053"))
    check(2 < low**2 < high**2 < 3)
    print("D interval and nonvanishing factors verified.")


if __name__ == "__main__":
    level14()
    hardy()
    algebra()
    print("All golden checks passed.")

