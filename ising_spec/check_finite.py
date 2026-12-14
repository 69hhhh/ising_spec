"""Small finite checks for ising_mass.tex. Python 3 + NumPy.
These tests only check exact finite identities to floating-point accuracy.
"""
from itertools import product
import numpy as np

BETA = np.arcsinh(1.0) / 2


def spin_table(n):
    return np.array(list(product((-1, 1), repeat=n)), dtype=int)


def covariance(weights, f, g):
    return weights @ (f*g) - (weights @ f)*(weights @ g)


def check_replicas():
    # Enumerate the two replicas and every allowed bond subset on a 2x2 square.
    edges = [(0, 1), (2, 3), (0, 2), (1, 3)]
    h = np.array([0.121, 0.11, 0.09, 0.102])
    spins = spin_table(4)
    w = np.exp(spins @ h + BETA*sum(spins[:, i]*spins[:, j] for i,j in edges))
    w /= w.sum()
    f = spins[:, 0]*spins[:, 1] + 0.3*spins[:, 0]
    g = np.exp(0.23*spins[:, 2]-0.19*spins[:, 3])
    p = 1 - np.exp(-4*BETA)
    pos = np.zeros((4, 4))
    total = masked = 0.
    for i, x in enumerate(spins):
        for j, y in enumerate(spins):
            s = (x-y)//2
            allowed = [(u,v) for u,v in edges if s[u] == s[v] != 0]
            for word in product((False, True), repeat=len(allowed)):
                weight = w[i]*w[j]*p**sum(word)*(1-p)**(len(word)-sum(word))
                total += weight
                roots = np.arange(4)
                for (u,v), flag in zip(allowed,word):
                    if flag:
                        roots[roots == roots[v]] = roots[u]
                connected = (roots[:,None] == roots[None,:]) & (s[:,None] != 0)
                pos += weight*(connected & (s[:,None] == 1))
                if connected[:2,2:].any():
                    masked += 0.5*weight*(f[i]-f[j])*(g[i]-g[j])
    cov = spins.T @ (w[:,None]*spins) - np.outer(w @ spins, w @ spins)
    return {'replica probability':abs(total-1), 'oriented factor 4':np.max(abs(4*pos-cov)),
            'masked covariance':abs(masked-covariance(w,f,g))}


def check_transfer():
    # Keep the same mesh and field for both axis choices.
    N = 2
    a = 1/N
    h = 0.37*a**(15/8)
    def build(q):
        rows = spin_table(N*q)
        V = BETA*(rows*np.roll(rows,1,axis=1)).sum(axis=1)+h*rows.sum(axis=1)
        T = np.exp(0.5*(V[:,None]+V[None,:]) + BETA*(rows @ rows.T))
        evals, basis = np.linalg.eigh(T)
        assert evals[0] > 0
        return evals[-1], evals/evals[-1], basis, T/evals[-1], rows
    table = {q:build(q) for q in (2,3,4)}
    def G(q):
        return N*np.log(table[q][0])
    def logR(q,t):
        return np.log(np.sum(table[q][1]**(N*t)))
    result = {'torus rotation':max(abs(t*G(q)+logR(q,t)-q*G(t)-logR(t,q))
                                 for q,t in ((2,3),(4,3),(2,4)))}
    q,t = 2,3
    result['doubling identity'] = abs(logR(2*q,t)-2*logR(q,t)
                  - t*(2*G(q)-G(2*q)) - logR(t,2*q)+2*logR(t,q))
    q = 3
    _, ev, Q, T, rows = table[q]
    ground = Q[:,-1]
    # A one-time insertion, smeared in the spatial direction.
    b = rows[:,0] + 0.22*rows[:,1]
    v = T @ ((b-(ground**2)@b)*ground)
    translations = []
    index = {tuple(row):i for i,row in enumerate(rows)}
    for r in range(N*q):
        translations.append(np.eye(len(rows))[
            [index[tuple(np.roll(row,-r))] for row in rows]])
    max_error = 0.
    for mode in range(N*q):
        phase = np.exp(-2j*np.pi*mode*np.arange(N*q)/(N*q))
        Pi = sum(z*U for z,U in zip(phase,translations))/(N*q)
        weights = q*abs(Q.T @ (Pi @ v))**2
        for n in range(4):
            lhs = weights @ (ev**(N*n))
            Tn = np.linalg.matrix_power(T,N*n)
            rhs = a*sum(z*(v @ Tn @ U @ v) for z,U in zip(phase,translations))
            max_error = max(max_error,abs(lhs-rhs))
    result['momentum normalization'] = max_error
    return result


if __name__ == '__main__':
    for name, value in {**check_replicas(), **check_transfer()}.items():
        print(f'{name:28} {value:.3e}')
        assert value < 1e-11
