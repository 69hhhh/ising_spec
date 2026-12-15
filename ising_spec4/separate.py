"""Two chiralities. Finite-field part of the local-field separation lemma.
Uses only finite systems, no Jacobian or lifting computations at infinity.
Sparse elimination follows the monomial-multiple test in ising_spec3/large_cut.py.
"""
from itertools import combinations_with_replacement
from functools import cache
from math import isqrt
from events import rows

P = 1000081
ROOT = 860013
orders = (7, 11, 13, 17, 19, 23, 29)


@cache
def mass(i, s=1):
    def h(j):
        return (pow(ROOT, s*j, P) + pow(ROOT, -s*j, P)) % P
    b, c = h(6), h(1)
    d, f = b*h(7), b*h(4)
    return dict(zip("ABCDFGHJ", (1, b, c, d, f, b*c, b*d, c*d)))[i] % P


def coeff(i, s):
    return mass(i, s)*pow(mass(i), -s, P) % P


# Encode monomials by base 128. Check degree before using this convention.
def lin(*terms):
    out = {}
    for c, a in terms:
        for k, v in a.items():
            out[k] = (out.get(k, 0)+c*v) % P
    return {k: v for k, v in out.items() if v}


def mul(a, b):
    vals = {}
    for i, u in a.items():
        for j, v in b.items():
            vals[i+j] = (vals.get(i+j, 0) + u*v) % P
    return {k: v for k, v in vals.items() if v}


def power_sums(el):
    a = [{0: len(el)}]
    for s in range(1, max(orders)+1):
        terms = [((-1)**j, mul(f, a[s-j-1]))
                 for j, f in enumerate(el) if j+1 < s]
        if s <= len(el):
            terms.append((s*(-1)**(s-1), el[s-1]))
        a.append(lin(*terms))
    return a


def systems(t, target):
    x, y, z = ({i: 1} for i in (1, 128, 128**2))
    total = {0: mass(target)}
    if t in ("AAAA", "AAAB", "AAA"):
        if t == "AAAB":
            a = power_sums([lin((1, total), (-1, x)), y, z])
            sums = {j: lin((1, a[j]), (coeff("B", j), {j: 1})) for j in orders}
            wt = (1, 2, 3)
        else:
            a = power_sums([total, x, y, z][:len(t)])
            sums = {j: a[j] for j in orders}
            wt = (2, 3, 4 if len(t) == 4 else 100)
    else:
        assert 1 <= len(t) <= 3
        variables = [x, y][:len(t)-1]
        last = lin((1, total), *((-1, b) for b in variables))
        a = power_sums([last])
        sums = {j: lin((coeff(t[-1], j), a[j]),
                       *((coeff(i, j), {u*j: 1}) for i, u in zip(t[:-1], (1, 128))))
                for j in orders}
        wt = tuple(1 if i < len(t)-1 else 100 for i in range(3))
    return {j: lin((1, sums[j]), (-mass(target, j), {0: 1})) for j in orders}, wt


def eliminate(t, target, cap=28):
    fs, (u, v, w) = systems(t, target)
    assert max(cap, max(orders)) < 128
    def weight(k):
        return (k % 128)*u + (k//128 % 128)*v + (k//128**2)*w
    basis = [(a*u+b*v+c*w, a+128*b+128**2*c)
             for a in range(cap//u+1)
             for b in range((cap-a*u)//v+1)
             for c in range((cap-a*u-b*v)//w+1)]
    basis.sort()
    col = {k: j for j, (_, k) in enumerate(basis)}
    agenda = []
    for j, f in fs.items():
        if f:
            d = max(map(weight, f))
            agenda.extend((d+s, j, k) for s, k in basis if d+s <= cap)
    pivots = {}
    largest = 0
    for deg, order, shift in sorted(agenda):
        largest = max(largest, order)
        row = {col[i+shift]: a for i, a in fs[order].items()}
        while row:
            lead = max(row)
            if lead == 0:
                assert row[lead] != 0
                return deg, len(pivots)+1, largest
            if lead not in pivots:
                inv = pow(row[lead], -1, P)
                pivots[lead] = {j: v*inv % P for j, v in row.items()}
                break
            scale = row[lead]
            for j, v in pivots[lead].items():
                r = (row.get(j, 0) - v*scale) % P
                if r:
                    row[j] = r
                else:
                    row.pop(j, None)
    raise ArithmeticError((t, target, cap))


def run():
    if not __debug__:
        raise RuntimeError("Run without -O")
    assert all(P % j for j in range(2, isqrt(P)+1))
    assert pow(ROOT, 60, P) == 1 and all(pow(ROOT, j, P) != 1 for j in (30, 20, 12))
    m = rows(1)
    pairs = ("AA", "AA", "AA", "AB", "AC", "BB", "AF", "DD")
    assert all(mass(i, j) != 0 for i in m for j in (1, *orders))
    assert len({coeff(i, 7) for i in m}) == 8
    cases = []
    for i, pair in zip(m, pairs):
        gap = sum(m[a] for a in pair)
        assert m[i] < gap < 5
        out = {}
        for n in range(1, 5):
            for t in combinations_with_replacement(m, n):
                cost = sum(m[j] for j in t)
                if cost > gap or ''.join(t) == pair or t == (i,):
                    continue
                assert cost < gap
                out[''.join(t)] = eliminate(''.join(t), i)
        cases.extend(out.values())
        print(i, len(out), max(out.values()), "highest spin", max(r[2] for r in out.values()))
    assert len(cases) == 66
    print("Finite reductions for 66 tables PASS. Maximum degree / rank / spin:",
          tuple(map(max, zip(*cases))))


if __name__ == "__main__":
    run()

