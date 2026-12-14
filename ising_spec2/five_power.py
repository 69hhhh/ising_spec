"""Exact auxiliary calculation for five_power.tex. Run with Python and SymPy."""
import sympy as sp


def check():
    u, v, w = sp.symbols("u v w")
    a = (1, 2, 3, -6)
    p = [4, 0, -2*u, 3*v]
    for j in range(4, 20):
        p.append(sp.expand(-u*p[-2] + v*p[-3] - w*p[-4]))
    assert p[7] == sp.expand(7*v*(u**2-w))
    assert sp.expand(p[13].subs(w, u**2) - 13*u**2*v**3) == 0
    print("p7 =", sp.factor(p[7]), "and p13 at w = u^2 is", sp.factor(p[13].subs(w,u**2)))

    def goal(j):
        return sum(t**j for t in a)

    def equation(j):
        expr = (p[j]-goal(j)).subs(w, u**2 - sp.Rational(goal(7), 7)/v)
        num, den = sp.cancel(expr).as_numer_denom()
        assert sp.Poly(den, v).is_monomial
        return num

    rows = [sp.resultant(equation(11), equation(j), u) for j in (13,17,19)]
    common = sp.Poly(sp.gcd_list(rows), v).monic().as_expr()
    assert common == sp.expand(v**4*(v+60))
    print("monic gcd of the three resultants:", sp.factor(common))
    q = sp.gcd(*(equation(j).subs(v,-60) for j in (11,13)))
    assert sp.Poly(q,u).monic().as_expr() == u+25
    assert (-25)**2 - sp.Rational(goal(7),7)/(-60) == -36
    print("at v = -60, monic gcd in u: u + 25; w = -36")
    det = sp.Matrix([[t**j for j in (0,6,10,12)] for t in a]).det()
    assert det == 4646428564377600
    print("Jacobian without row factors:", det)


if __name__ == "__main__":
    check()
