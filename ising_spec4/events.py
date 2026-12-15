"""Order the single and double thresholds and certify the reflection test."""
from pathlib import Path
import sys
from itertools import combinations_with_replacement, combinations
from math import gcd
deps = Path(__file__).resolve().parent / "tmp" / "deps"
if deps.exists():
    sys.path.insert(0, str(deps))
from flint import arb, ctx
ctx.prec = 160


def rows(s):
    x = arb.pi() * s / 30
    b, c = 2*(6*x).cos(), 2*x.cos()
    d, f = 2*b*(7*x).cos(), 2*b*(4*x).cos()
    return dict(zip("ABCDFGHJ", (arb(1), b, c, d, f, b*c, b*d, c*d)))


def run():
    if not __debug__:
        raise RuntimeError("Run without -O")
    m, q = rows(1), rows(7)
    g = dict(zip(m, (2, 2, 2, 1+m['B'], 1+m['C'], 2*m['B'], 1+m['F'], 2*m['D'])))
    items = [(sum(m[i] for i in t), ''.join(t)) for n in (1, 2)
             for t in combinations_with_replacement(m, n)]
    items.sort(key=lambda a: float(a[0]))
    assert len(items) == 44 and all(y-x > arb("1e-6")
                                   for (x, _), (y, _) in zip(items, items[1:]))
    assert all(m[i] < g[i] < 5 for i in m)
    print("Event order:", ' '.join(n for _, n in items))
    print("Min gap:", min(y-x for (x, _), (y, _) in zip(items, items[1:])).str(15))
    assert all(abs(rows(s)[i]) > 0 for s in (1, 7, 11, 13, 17, 19, 23, 29) for i in m)
    for i, j in combinations(m, 2):
        assert abs(q[i]/m[i]**7-q[j]/m[j]**7) > 0
    print("Nonzero charges, distinct q7/m^7 for all 28 unlike pairs PASS")
    for k in range(1, 61):
        for a in range(k):
            if gcd(a, k) == 1:
                for u in range(1, 41):
                    assert ((k*u-1)*(1-a*u) - (u-1)) % 2 == 0
    print("Primitive-cycle parity sample k<=60, u<=40 PASS")


if __name__ == "__main__":
    run()

