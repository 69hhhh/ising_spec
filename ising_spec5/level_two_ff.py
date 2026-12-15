"""Finite cross-checks for Sections 45 and 46. Run from the manuscript directory."""
from collections import Counter, defaultdict
from math import comb, isqrt

from residue_ff import generate
from universal_ff import check, solve


def roots_and_endpoint(p):
    """Compare multiplicities, including those at +/-1 before cancellation."""
    a, k, n = (p+1)//6, (p+3)//2, (p-3)//2
    roots = Counter((6*j-1) % p for j in range(2*a+1))
    roots.update((2-3*j) % p for j in range(1, 2*a+1))
    roots.update((1-6*j) % p for j in range(2*a+1))
    factors = Counter({0: 2})
    for j in range(a-1):
        factors.update(6*j+i for i in (4, 5, 5, 6, 6, 7))
    check(roots == factors + Counter({1: 3, p-1: 3}), ('roots', p))
    lead = -3*pow(2, -k, p) % p

    def evaluate(y):
        v = lead
        for x, e in factors.items():
            v = v * pow(y-x, e, p) % p
        return v

    # Classical Lax calculation in Lemma 45.2, independent of the level-two mode.
    h = (2*p+2)//3
    C = h * pow((-1)**k*comb(h, k), -1, p) * (-1)**(a-1) * pow(3, -n-2, p)
    check(evaluate(1) == evaluate(-1) == pow(2, n-1, p)*C % p, ('endpoint', p))
    y0 = -11*pow(5, -1, p) % p
    if p % 30 in (17, 29):
        check(evaluate(y0) != 0 and (y0*y0-1) % p, ('Ising', p))
    return evaluate


def insert_jet(state, i, alpha, t, p):
    """Apply t L_{-i-2} to a Heisenberg occupation polynomial."""
    result = defaultdict(int)
    for w, c in state.items():
        for j in range(i+1):
            result[tuple(sorted(w+(j, i-j)))] += c
        result[tuple(sorted(w+(i+1,)))] += c*alpha*(i+1)
        for h, j in enumerate(w):
            tail = w[:h]+w[h+1:]
            result[tuple(sorted(tail+(i+j+2,)))] += c*t*(j+1)
    return {v: c % p for v, c in result.items() if c % p}


def project(terms, p, alpha, t):
    """Form f and g by normal ordering. Coefficients are in ascending order."""
    f, g = [0]*(p+3), [0]*(p+2)
    for word, c in terms.items():
        state = {(): c*pow(t, (p+3)//2-len(word), p) % p}
        for j in reversed(word):
            state = insert_jet(state, j-2, alpha, t, p)
        for v, z in state.items():
            l, n0, n1 = len(v), v.count(0), v.count(1)
            check(l+sum(v) == p+3, 'wrong weight')
            h = z*(-1)**sum(v)
            f[l-1] += h*(n0-n1)
            if l >= 2:
                g[l-2] += h*comb(n0, 2)
    return [x % p for x in f], [x % p for x in g]


def phi(p, t):
    """Two-chain product in r, with neither Virasoro nor residue data."""
    y = (t+2)*pow(t-2, -1, p) % p
    a = (p+1)//6
    u = [6]
    inv = pow(y-1, -1, p)
    half = pow(2, -1, p)
    for x, z, N in ((-y-1, -y+1, 2*a), ((y-1)*half, (y+1)*half, a)):
        roots = [x+6*j for j in range(N+1)] + [y-3-z+6*j for j in range(1, N+1)]
        for root in roots:
            u = [(b-root*inv*c) % p for b, c in zip([0]+u, u+[0])]
    return u


def cross_check(p):
    # Recompute the full modular triangular recursion, stopping before [k,k].
    data = {}
    k = (p+3)//2
    for t in range(1, p):
        central = (13-6*(t+pow(t, -1, p))) % p
        d = (12*t-40+192*pow(t, -1, p)) % p
        partial = {}
        rho = solve(p+2, p, generate(central, d, p), partial=partial)
        check(rho is not None and (k, k) not in partial, ('pivot', p, t))
        data[t] = (rho, partial)
    for t in range(1, p):
        rho, W = data[t]
        A, B = t-1, (2-t*pow(2, -1, p)) % p
        L = pow(t, k-2, p)*rho % p
        rho2, V = data[4*pow(t, -1, p) % p]
        check(rho == rho2, ('dual', p, t))
        f, g = project(W, p, A, t)
        h, i = project(V, p, B, t)
        # Omitting [k,k] independently may change the r and r^2 coefficients
        # by a multiple of (2tr,4r^2). It drops out of 2rf-tg in either lift.
        check(f[3:] == h[3:] and g[3:] == i[3:], ('high', p, t))
        check((f[2]-h[2]-g[1]+i[1]-2*L*(A-B)) % p == 0, ('cubic', p, t))
        if t == 2:
            continue
        F = phi(p, t)
        check(F[0] == t*t*L % p, ('constant', p, t))
        for alpha, ff, gg in ((A, f, g), (B, h, i)):
            P = [(2*b-t*c) % p for b, c in zip([0]+ff, gg+[0, 0])]
            # q_alpha (t-H_alpha), scaled with the pole L.
            for j, b in enumerate((-t, 2*alpha, 4)):
                for l, c in enumerate((t, alpha, -1)):
                    P[j+l] = (P[j+l]-L*b*c) % p
            check(P == F, ('entire projected polynomial', p, t, alpha))
    print(f"p={p}: both Fock projections for all {p-1} nonzero parameters checked.")


if __name__ == '__main__':
    primes = [p for p in range(11, 1001, 6) if all(p % d for d in range(2, isqrt(p)+1))]
    for p in primes:
        roots_and_endpoint(p)
    print(f"Checked roots and endpoints for {len(primes)} primes through {primes[-1]}.")
    for p in (11, 17, 23):
        cross_check(p)
    print("Level-two projection checks passed.")
