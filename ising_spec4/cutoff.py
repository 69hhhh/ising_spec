"""Enclose the critical zero-momentum second-order truncation error with Arb.
All energies here are dimensionless.  The cutoff L is FZ's fermion level.
By log-convexity of Gamma, for a=1/8,
  (n+1)^(a-1) <= (n+a)^(a-1) <= Gamma(n+a)/Gamma(n+1) <= n^(a-1).
For the upper inequality interpolate between n and n+1.
For the lower interpolate n+1 between n+a and n+a+1.
Thus the summand is between (n+1)^(-11/4) and n^(-11/4)
times 1/(2 Gamma(a)^2). Integrate these decreasing functions.
"""
import sys
from pathlib import Path

deps = Path(__file__).resolve().parent / "tmp" / "deps"
if deps.exists():
    sys.path.insert(0, str(deps))
from flint import arb, ctx


def run():
    ctx.prec = 160
    a = arb(1) / 8
    c = 2 / (7 * a.gamma() ** 2)
    print("Leading constant in FZ level convention", c.str(19))
    levels = (5, 10, 11, 12, 50, 100, 1000, 10000)
    end = 120000
    pow_ = -arb(7) / 4
    low = c * arb(end + 2) ** pow_
    high = c * arb(end) ** pow_
    u = (arb(end) + a).gamma() / (a.gamma() * arb(end+1).gamma())
    for n in range(end, 0, -1):
        term = u*u/(2*n+a)
        low += term
        high += term
        u *= n/(n-1+a)
        L = n-1
        if L in levels:
            main = c*arb(L)**pow_
            assert low > c * arb(L+2)**pow_ and high < main
            tail = low.union(high)
            print(f"L={L:5d}  g^2 coefficient {tail.str(16)}  ratio to leading {(tail/main).str(13)}")
    assert u.contains(1)
    print("Arb bounds on vacuum second-order tails PASS (no finite-field fit)")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    run()
