"""Finite-field certificate for the generic two-jet lemma in filter_ff.tex."""
import sympy as sp

X = sp.Symbol("X")
prime = 1000003
assert sp.isprime(prime)
spins = (1, 7, 11, 13, 17, 19, 23, 29)
E = sorted((i+29)//2 for s in spins for i in (s, -s))
print("p =", prime, "E =", E)


def certificate(m):
    T = list(range(2, m+2))
    M = sp.Matrix([[t**e for e in E] for t in T] +
                  [[e*t**e for e in E] for t in T])
    piv = M.rref()[1]
    assert len(piv) == 2*m
    minor = int(M[:, list(piv)].det()) % prime
    assert minor
    null = M.nullspace()
    D = sp.prod((X-t)**2 for t in T)
    basis = []
    for column in null:
        # The free coordinates of these columns form the identity mod p.
        assert all(int(a.q) % prime for a in column)
        f = sp.Poly(sum(a*X**e for a, e in zip(column, E)), X, domain="QQ")
        den, quotient = f.exquo(sp.Poly(D, X, domain="QQ")).clear_denoms(convert=True)
        assert int(den) % prime
        basis.append(quotient.set_modulus(prime))
    W = []
    for i, f in enumerate(basis):
        for g in basis[:i]:
            w = f*g.diff()-g*f.diff()
            W.append(w.exquo(sp.Poly(X**2, X, modulus=prime)))
    d = max(w.degree() for w in W)
    common = W[0]
    for w in W[1:]:
        common = common.gcd(w)
    assert d == 52-4*m and common.degree() == 0
    print(f"m={m}  minor={minor}  nullity={len(null)}  pairs={len(W)}  degree={d}  gcd=1")


for m in range(1, 7):
    certificate(m)
print("Two-jet certificate passed for n=2,...,7")
# Degree and shifted-index checks for the fourteen- and fifteen-leg arguments.
def shift_indices(j):
    return {a for a in E if all(a+3*i in E for i in range(j+1))}

E1, E2 = shift_indices(1), shift_indices(2)
assert len(E1)==12 and min(E)==0 and max(E)==29
assert not {1,2,27,28}.intersection(E)
assert {0,3,5,6}<=E1
assert E1 | {e+3 for e in E1} == set(E)
assert {3,6} <= E1 & {e+3 for e in E1}
assert set(range(8,48))<={a+b for a in E1 for b in E}
assert set(range(8,45))<={a+b for a in E2 for b in E}
for h in (6,1):
    # The two squared constituent roots have ratio zeta_60^(4h).
    assert (12*h)%60 and (4*h)%60
    # Their spin-7 coefficient differs from the mass and its negative.
    assert (7*h-h)%30 and (7*h+h)%30
print("Shift indices and the B,C root ratios passed for the n=14,15 proof")
assert all(a%3 in (0,2) for a in E)
assert {0,3,5,26}<=E1
print("Critical 16-slot exponent supports passed")
