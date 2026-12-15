"""Exact finite checks for the counting and strip lemmas. Python 3.10+, stdlib."""
import json
from pathlib import Path
from fractions import Fraction as Q
from itertools import permutations, product
from collections import Counter
from math import factorial

ROOT = Path(__file__).resolve().parent
n = 8
I = range(n)
edges = [(1, 3), (3, 5), (5, 7), (7, 8), (8, 6), (6, 2), (8, 4)]
A = [[0] * n for _ in I]
for a, b in edges:
    A[a-1][b-1] = A[b-1][a-1] = 1


def block_table():
    zero = [[0] * n for _ in I]
    r = [zero, [[int(i == j) for i in I] for j in I]]
    for h in range(1, 30):
        r.append([[sum(A[i][k] * r[h][k][j] for k in I) - r[h-1][i][j]
                   for j in I] for i in I])
    assert r[-1] == zero
    assert all(r[30-h] == r[h] for h in range(31))
    assert min(x for m in r for row in m for x in row) == 0
    table = json.loads((ROOT / "S.json").read_text(encoding="utf-8-sig"))
    assert set(table) == set(map(str, range(1, 9)))
    totals = []
    for i in I:
        row = []
        for j in I:
            raw = table[str(i+1)][str(j+1)]
            assert raw == table[str(j+1)][str(i+1)]
            b = {int(k): v for k, v in raw.items()}
            assert all(1 <= k <= 15 and isinstance(v, int) and v > 0 for k, v in b.items())
            for h in range(1, 30):
                count = sum(A[i][k] * r[h][k][j] for k in I)
                assert count == (1 + (h == 15)) * b.get(min(h, 30-h), 0)
            row.append(sum(b.values()))
            assert row[-1] % 2 == (i == j)
        totals.append(sum(row))
    assert max(totals) == 269
    # t>=8 gives exp(t)>8*269, by the positive Taylor series.
    assert sum(Q(8**j, factorial(j)) for j in range(14)) > 8 * max(totals)
    print("Block multiplicities A R_h, reflection and parity: 64 x 29 PASS")
    print("Integral row sums of |K|:", totals, "contraction range t >= 8 PASS")


def cyclo(poly):
    # Phi_60 = X^16 + X^14 - X^10 - X^8 - X^6 + X^2 + 1.
    coeff = [0] * 60
    for k in poly:
        coeff[k % 60] += 1
    for j in range(59, 15, -1):
        c = coeff[j]
        for shift, sign in ((16, 1), (14, 1), (10, -1), (8, -1), (6, -1), (2, 1), (0, 1)):
            coeff[j-16+shift] -= sign * c
    return tuple(coeff[:16])


def rank(a):
    a = [[Q(x) for x in row] for row in a]
    h = 0
    for j in range(len(a[0])):
        i = next((i for i in range(h, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[i], a[h] = a[h], a[i]
        for i in range(h + 1, len(a)):
            f = a[i][j] / a[h][j]
            a[i] = [x - f * y for x, y in zip(a[i], a[h])]
        h += 1
    return h


def masses():
    mul = lambda s, t: [i+j for i in s for j in t]
    c = lambda i: [i, -i]
    b, d = c(6), mul(c(6), c(7))
    m = [[0], b, c(1), d, mul(b, c(4)), mul(b, c(1)), mul(b, d), mul(c(1), d)]
    for i in I:
        assert cyclo(mul(c(1), m[i])) == cyclo([k for j in I if A[i][j] for k in m[j]])
    assert rank([cyclo(x) for x in m]) == 8
    # Positive entries and rational independence imply distinct primitive rays.
    print("A m = 2 cos(pi/30) m in Q(zeta_60); rational rank 8 PASS")


def cycles():
    for n0 in range(1, 9):
        counts = Counter()
        for perm in permutations(range(n0)):
            seen, lens = set(), []
            for i in range(n0):
                if i in seen:
                    continue
                j, k = i, 0
                while j not in seen:
                    seen.add(j)
                    j = perm[j]
                    k += 1
                lens.append(k)
            counts[tuple(sorted(lens))] += 1
        for lens, count in counts.items():
            f = Q(1)
            for r, nr in Counter(lens).items():
                f /= r**nr * factorial(nr)
            assert f == Q(count, factorial(n0))
        for eta in (-1, 1):
            w = sum(Q(v * eta**(n0-len(k)), factorial(n0)) for k,v in counts.items())
            assert w == (n0 == 1 or eta == 1)
            assert Q(counts[(n0,)] * eta**(n0-1), factorial(n0) * n0) == Q(eta**(n0-1), n0*n0)
    print("All cycle types through 8 slots, both signs and 1/k^2 PASS")


def determinant(m):
    a = [[Q(x) for x in row] for row in m]
    s = Q(1)
    for j in range(len(a)):
        i = next((k for k in range(j, len(a)) if a[k][j]), None)
        if i is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            s *= -1
        s *= a[j][j]
        for i in range(j+1, len(a)):
            t = a[i][j] / a[j][j]
            a[i] = [x - t*y for x, y in zip(a[i], a[j])]
    return s


def forests(q):
    # Distinct labelled vertices, nonconstant r_i. Compare three independent computations.
    idx = range(q)
    r = [2+i % 3 for i in idx]
    e = [i*i+3 for i in idx]
    edge = [[r[j]*((i+1)*(j+1)-11) if i != j else 0 for j in idx] for i in idx]
    coeff = [0]*(q+1)
    for parent in product(idx, repeat=q):
        weight, roots = 1, 0
        for i,j in enumerate(parent):
            if i == j:
                weight *= e[i]
                roots += 1
            else:
                weight *= edge[i][j]
                a = j
                for _ in idx:
                    if a == parent[a]:
                        break
                    a = parent[a]
                else:
                    weight = 0
                    break
        coeff[roots] += weight
    full = (1 << q) - 1
    for L in range(1, q + 2):
        z, connected = {0: Q(1)}, {}
        for mask in range(1, full+1):
            subset = [i for i in idx if mask >> i & 1]
            matrix = [[L*e[i]+sum(edge[i][k] for k in subset) if j == i else -edge[i][j]
                       for j in subset] for i in subset]
            z[mask] = determinant(matrix)
            # Remove forests split at the component containing the least label.
            value = z[mask]
            s = (mask-1) & mask
            while s:
                if s & (mask & -mask):
                    value -= connected[s] * z[mask ^ s]
                s = (s-1) & mask
            connected[mask] = value
        assert z[full] == sum(w*L**i for i, w in enumerate(coeff))
        assert connected[full] == L * coeff[1]
    return coeff[1]


def interpolation():
    from itertools import combinations
    for m in range(1, 17):
        for nodes in combinations(range(1, m+3), m):
            a = {}
            for j in nodes:
                a[j] = Q(1)
                for k in nodes:
                    if k != j:
                        a[j] *= Q(k, k-j)
            for p in range(m):
                assert sum(a[j]*j**p for j in nodes) == int(p == 0)
    print("All two-node omissions and Lagrange moments through order 16 PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable Python assertions.")
    block_table()
    masses()
    cycles()
    print("Jacobian / enumerated forests / labelled cumulant samples q=1..6:",
          [forests(q) for q in range(1, 7)], "PASS")
    interpolation()
    print("Finite algebra only. No physical pressure bound or convergence of local columns is tested.")


