"""Chiral residues by normal products of free Majorana fermions.
Integers label twice the positive creation energy. NS, even part."""
from functools import cache
from itertools import combinations
from collections import defaultdict
from math import comb
from flint import fmpz_mat
import fusion_gram as f

@cache
def subsets(v,k):
    for_ret=[]
    for ii in combinations(range(len(v)),k):
        sign=(-1)**(sum(ii)-k*(k-1)//2)
        for_ret.append((tuple(v[i] for i in ii),tuple(x for j,x in enumerate(v) if j not in ii),sign))
    return for_ret

@cache
def basis(n,k,start=1):
    if k==0:return ((),) if n==0 else ()
    if k==1:return ((n,),) if n>=start and n%2 else ()
    return tuple((a,)+s for a in range(start,n//k+1,2) for s in basis(n-a,k-1,a+2))

@cache
def entry(s,c):
    q=(s-1)//2
    b=(c-1)//2
    return comb(b,q) if b>=0 else (-1)**q*comb(q-b-1,q)

def minor(S,C):
    return int(fmpz_mat([[entry(s,c) for c in C] for s in S]).det())

def sortedmerge(C,V):
    if any(c in V for c in C):return (),0
    return tuple(sorted(C+V)),(-1)**sum(c>v for c in C for v in V)

def wick(s,n,v):
    target=f.idx(n+s)
    out=[0]*len(target)
    groups=defaultdict(list)
    for S,z in zip(f.x(s+1),f.J(s)):
        if z:groups[len(S)].append((S,z))
    cap=max(groups)
    # D lists annihilated modes in increasing order in the field.
    # In applying the product, the last mode acts first.
    bank=defaultdict(lambda:defaultdict(list))
    for U,b in zip(f.x(n),v):
        if not b:continue
        for j in range(1,min(len(U)+1,cap)):
            for D,V,sig in subsets(U,j):
                bank[j,sum(D)][D].append((V,b*sig*(-1)**(j*(j-1)//2)))
    for ell,terms in groups.items():
        for j in range(1,ell):
            J=defaultdict(int)
            for S,z in terms:
                for A,B,sg in subsets(S,ell-j):
                    J[A,B]+=z*sg
            aa=sorted({A for A,B in J});bb=sorted({B for A,B in J})
            Z=fmpz_mat([[J[A,B] for B in bb] for A in aa])
            for (h,d),table in bank.items():
                if h!=j:continue
                Crows=basis(d+2*s,ell-j)
                if not Crows:continue
                Drows=list(table)
                P=fmpz_mat([[minor(A,C) for A in aa] for C in Crows])
                R=fmpz_mat([[minor(B,tuple(-x for x in D)) for D in Drows] for B in bb])
                M=(P*Z*R).tolist()
                for C,row in zip(Crows,M):
                    for D,q in zip(Drows,row):
                        if not q:continue
                        for V,b in table[D]:
                            y,t=sortedmerge(C,V)
                            if t:out[target[y]]-=t*b*int(q)
    return out,4**(s+1)*2**s

def checksmall():
    for s,n in [(7,8),(11,12),(13,9)]:
        u=[(-1)**i*(i+1) for i in range(len(f.x(n)))]
        f.check(wick(s,n,u)==f.resid(s,n,u))
    print('Virasoro / Wick cross-checks passed',flush=True)

if __name__=='__main__':
    checksmall()
    from commute import primary
    from time import monotonic
    start=monotonic()
    for a,s in [(7,29),(11,29),(13,29),(17,29),(19,23),(19,29),(23,29)]:
        z,d=wick(a,s+1,f.J(s))
        f.check(any(z) and not any(primary(a+s+1,z)))
        print(a,s,len(z),round(monotonic()-start,3),flush=True)
