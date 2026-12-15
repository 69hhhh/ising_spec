"""Exact checks for the diagonal recursion and its eight-species integral kernel."""
from collections import Counter
from itertools import product, permutations
from math import prod
from mixed_check import order, I, particles
from verify_ff import z, zero, check

edges = ((1,3),(2,6),(3,5),(4,8),(5,7),(6,8),(7,8))
V = {i: [j for j in particles if (min(i,j),max(i,j)) in edges] for i in particles}
M = {i: sum((z(h) for h in I[i]),zero) for i in particles}
# Entries of the numerator of K with common denominator X^15 + X^-15.
U = {}
N = {}
def shift(c,k):
    return Counter({d+k:a for d,a in c.items()})
def kernel():
    for i in particles:
        check(sum((M[j] for j in V[i]),zero)==(z(1)+z(-1))*M[i],"adjacency eigenvector")
        for j in particles:
            q = [order(i,j,h) for h in range(31)]
            check(q[0]==q[30]==0 and q==q[::-1] and min(q)>=0 and not q[15]%2, "pole pairing")
            c = Counter()
            for h in range(1,16):
                k = q[h] if h<15 else q[h]//2
                c[15-h]+=k
                c[h-15]+=k
            U[i,j]=c
            N[i,j]=sum(c.values())//2
            check(N[i,j]>0,"strictly positive kernel")
    for i in particles:
        for j in particles:
            lhs=shift(U[i,j],1)+shift(U[i,j],-1)
            rhs=sum((U[k,j] for k in V[i]),Counter())
            if j in V[i]:
                rhs.update([15,-15])
            check(lhs==rhs, ("Fourier identity", i,j))
    rows=[sum(N[i,j] for j in particles) for i in particles]
    check(max(rows)==269, "norm bound")
    print("All 64 Fourier Laurent identities and positive mass eigenvector passed")
    print("Row sums",rows)
    b=(0,4,8,16,20,51,63,152,445)
    diff=[prod(1+b[j] for j in V[i])-b[i]**2 for i in particles]
    check(min(diff)>=0,"constant subsolution")
    print("Plateau subsolution margins",diff)

def prufer(n):
    for seq in product(range(n), repeat=n-2):
        leaves=[1+seq.count(i) for i in range(n)]
        tree=[]
        for a in seq:
            b=leaves.index(1)
            tree.append(tuple(sorted([a,b])))
            leaves[a]-=1
            leaves[b]-=1
        tree.append(tuple(i for i in range(n) if leaves[i]))
        yield tuple(sorted(tree))

def combinatorics():
    # Keep every coefficient labelled by its edge set and its two selected endpoints.
    prev=None
    for n in range(2,7):
        ts=set(prufer(n))
        check(len(ts)==n**(n-2), "Cayley count")
        paths=set()
        for tree in ts:
            deg=[sum(i in edge for edge in tree) for i in range(n)]
            for i in range(n):
                if deg[i]==1 and prev is not None:
                    red=tuple(tuple(v-int(v>i) for v in edge) for edge in tree if i not in edge)
                    check(red in prev, "leaf restriction")
            if max(deg)<=2:
                a,b=[i for i,d in enumerate(deg) if d==1]
                paths.update(((a,b,tree),(b,a,tree)))
        chains={(s[0],s[-1],tuple(sorted(tuple(sorted(edge)) for edge in zip(s,s[1:]))))
                for s in permutations(range(n))}
        check(paths==chains,"oriented path coefficient")
        print("n, trees, oriented paths",n,len(ts),len(paths))
        prev=ts

if __name__=="__main__":
    kernel()
    combinatorics()
    print("Diagonal finite checks passed")
