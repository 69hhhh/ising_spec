"""Exact test of local Ising residue classes through weight 30.

Only integer/rational operations; Python 3.10+, SymPy. The certificate contains
chiral states, NOT particle form factors. See ising_currents.tex.
"""
from functools import cache
from math import factorial, gcd, lcm
from pathlib import Path
from fractions import Fraction as Q
import json
import sympy as sp

P = 1000003
MAX = 30


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


@cache
def partitions(total, low):
    """Strictly increasing doubled creation indices, of fixed parity."""
    if total == 0:
        return ((),)
    return tuple((i,)+J for i in range(low, total+1, 2)
                 for J in partitions(total-i, i+2))


def states(sector, n):
    return partitions(2*n, 1 if sector == "NS" else 2)


def create(i, v):
    if i in v:
        return (), 0
    pos = sum(x < i for x in v)
    return v[:pos]+(i,)+v[pos:], (-1)**pos


@cache
def move(sector, k, v):
    """4 L_{-k}. In R scale odd monomials by 1/sqrt(2)."""
    out = {}
    for j,a in enumerate(v):
        w,e = create(2*k+a, v[:j]+v[j+1:])
        if e:
            out[w] = e*(-1)**j*2*(a+k)
    for a in range(1 if sector == 'NS' else 2, k, 2):
        w,e = create(a,v)
        if e:
            w,f = create(2*k-a, w)
            if f:
                out[w] = 2*(k-a)*e*f
    if sector == "R":
        w,e = create(2*k,v)
        if e:
            out[w] = (-k if len(v)%2 else 2*k)*e
    return tuple(out.items())


def add(d, a, v):
    if a:
        for w,b in v.items():
            d[w] = d.get(w,0)+a*b
            if not d[w]:
                del d[w]


def apply(sector,k,v):
    ans = {}
    for w,b in v.items():
        for J,t in move(sector,k,w):
            ans[J] = ans.get(J,0)+t*b
    return {J:t for J,t in ans.items() if t}


@cache
def vir(sector, word):
    if not word:
        return {():1}
    return apply(sector,word[0],vir(sector,word[1:]))


def select(vector, pivots):
    """Return true only on a provable increase of rank over Q."""
    d = {i:x%P for i,x in vector.items() if x%P}
    while d:
        a = max(d)
        if a not in pivots:
            scale = pow(d[a],-1,P)
            pivots[a] = {i:x*scale%P for i,x in d.items()}
            return True
        scale = d[a]
        for i,x in pivots[a].items():
            val = (d.get(i,0)-x*scale)%P
            if val:
                d[i] = val
            else:
                d.pop(i,None)
    return False


def bases(sector,maxlev):
    full = [[()]]
    quotient = [[]]
    for n in range(1,maxlev+1):
        pivots, basis, extra = {}, [], []
        for k in range(1,n+1):
            for rest in full[n-k]:
                word = (k,)+rest
                if select(vir(sector,word),pivots):
                    basis.append(word)
                    if k != 1:
                        extra.append(word)
            if len(basis)==len(states(sector,n)):
                break
        check(len(basis)==len(states(sector,n)),(sector,n,"span"))
        expected = 0 if (sector,n)==("NS",1) else len(full[n-1])
        check(len(basis)-len(extra)==expected,(sector,n,"translation rank"))
        full.append(basis)
        quotient.append(extra)
    return full,quotient


@cache
def B(word,r):
    """16^len(word) 4^r r! times the (r+1/16,1/16) coefficient."""
    if r<0:
        return {}
    if not word:
        return vir("R",(1,)*r)
    k,tail = word[0],word[1:]
    ans = {}
    if r>=k:
        add(ans,4**(k+1)*factorial(r)//factorial(r-k),apply("R",k,B(tail,r-k)))
    add(ans,-(16*(r-sum(tail))+1-k),B(tail,r))
    return ans


def split(v,r):
    """v = remainder + 4 L_{-1} primitive by a triangular elimination."""
    rem, prim = v.copy(), {}
    # Raising the largest occupied mode gives the lexicographically largest
    # image when the labels are read from largest to smallest.
    for J in sorted(states("R",r-1),key=lambda I:I[::-1],reverse=True):
        pivot = J[:-1]+(J[-1]+2,) if J else (2,)
        if pivot not in rem:
            continue
        D = dict(move("R",1,J))
        t = Q(rem[pivot], D[pivot])
        prim[J] = t
        add(rem,-t,D)
    return rem,prim


def solve(s,words):
    coeffs = []
    for w in words:
        R,_ = split(B(w,s),s)
        coeffs.append(R)
    # Strip zero rows, clear row denominators, then exact rational nullspace.
    rows = []
    for i in states("R",s):
        row = [Q(col.get(i,0)) for col in coeffs]
        if any(row):
            m = lcm(*(t.denominator for t in row))
            vals = [int(m*t) for t in row]
            g = gcd(*vals)
            rows.append([x//g for x in vals])
    mat = sp.Matrix(len(rows),len(words),[x for row in rows for x in row])
    # Modular minor proves rank >= lower. Only use exact integer witnesses
    # for the reverse inequality. No conclusion from modular rank loss alone.
    pivots = {}
    for row in rows:
        select(dict(enumerate(row)),pivots)
    lower = len(pivots)
    if lower == len(words):
        return lower,None
    null = mat.to_DM().nullspace().to_Matrix()
    check(null.rows==1 and lower+1==len(words),(s,"rank discrepancy"))
    ns = [int(a) for a in null.row(0)]
    g = gcd(*ns)
    # Undo word-dependent scaling; integer coefficients of ordinary L modes.
    c = [(a//g)*16**len(w) for a,w in zip(ns,words)]
    g = gcd(*c)
    c = [a//g for a in c]
    check(any(c),"zero source")
    combo = {}
    for a,w in zip(c,words):
        add(combo,Q(a,16**len(w)),B(w,s))
    rem,prim = split(combo,s)
    check(not rem,"nonzero obstruction")
    rhs = apply("R",1,prim)
    check(rhs==combo,"primitive mismatch")
    # B_s(J) = L_-1 K. The physical correction used below is -pi K.
    J = [[a,list(w)] for a,w in zip(c,words) if a]
    K = [[str(Q(4*t,4**s*factorial(s))),list(I)] for I,t in sorted(prim.items()) if t]
    # Opposite ordering: Res_z J(z) sigma(0) from Taylor translation.
    # Horner evaluation of sum (-1)^(l-N) L_-1^(s-l) B_l / (s-l)!.
    C = {}
    for r in range(s+1):
        C = {I:t/4 for I,t in apply("R",1,C).items()}
        for a,w in zip(c,words):
            den = 16**len(w)*4**r*factorial(r)*factorial(s-r)
            add(C,Q(a*(-1)**(s+1-r),den), B(w,r))
    check(bool(C),"zero contact")
    c_rem, c_prim = split(C,s)
    check(not c_rem and apply("R",1,c_prim)==C,"contact translation")
    contact = [[str(t),list(I)] for I,t in sorted(C.items()) if t]
    derivative = vir("R",(1,)*s)
    # <sigma|L_1^s C>. Odd-length R basis vectors have norm squared 1/2.
    overlap = sum(a*derivative.get(I,0)/2**(len(I)%2) for I,a in C.items()) / 4**s
    check(isinstance(overlap,Q) and overlap,"vanishing spin two-point function")
    return lower,{"J":J,"K":K,"C":contact,"overlap":str(overlap)}


def main():
    check(sp.isprime(P),"modulus")
    _,vac = bases("NS",MAX)
    _,sig = bases("R",MAX-1)
    print("s  source  target  rank  kernel")
    proofs = {}
    table = []
    for s in range(1,MAX):
        d,e = len(vac[s+1]),len(sig[s])
        rank,witness = solve(s,vac[s+1])
        row = [s,d,e,rank,d-rank]
        table.append(row)
        print("%2d  %5d   %5d  %4d  %5d"%tuple(row))
        if witness:
            proofs[s] = witness
    print("nonzero kernels:",list(proofs))
    # Compare with the E8 exponents only after computing the maps.
    x = sp.symbols("x")
    adjacency = sp.zeros(8)
    for i,j in ((1,3),(3,5),(5,7),(7,8),(8,6),(6,2),(8,4)):
        adjacency[i-1,j-1]=adjacency[j-1,i-1]=1
    target = sp.expand(x**8*adjacency.charpoly().as_expr().subs(
                        adjacency.charpoly().gen, x+x**-1))
    check(target==sp.cyclotomic_poly(60,x),target)
    check(list(proofs)==[s for s in range(1,30) if gcd(s,60)==1],"unexpected spin set")
    for s in proofs:
        test = sp.expand(x**(s-1)*(4*sp.chebyshevt(s,x/2)*sp.chebyshevt(s,1/(2*x))-1))
        f = (x**4-3*x**2+1)*(x**4-4*x**2+1)
        check(sp.rem(test,f,x)==0,("fusion ambiguity",s))
        if s == 7:
            check(sp.expand(test+7*(x**2-1)**2*f)==0,"spin 7 factorization")
    data = dict(conventions="J: ordinary negative Virasoro words. K,C: scaled Ramond basis with doubled indices. B_s(J) = L_-1 K. C = Res_z J(z) sigma(0).",
                table=table,certificates=proofs)
    dest = Path(__file__).with_name("ising_currents_certificate.json")
    dest.write_text(json.dumps(data,ensure_ascii=False,indent=1)+"\n",encoding="utf-8")
    print("wrote",dest.name)


if __name__ == "__main__":
    main()
