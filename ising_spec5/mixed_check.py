"""Exact, bounded checks for the mixed-leg proof. Angles are in pi/30 units."""
from collections import deque, Counter
from functools import lru_cache
from itertools import product
from verify_ff import chains, z, zero, check

I = ((),)+chains
particles = range(1,9)
P = {2,10,12,18,20,28}
def sort(T):
    return tuple(sorted(T, reverse=True))

def moves(T):
    for short,long,bad in [
        ((0,), (10,-10), {22,30,38}),
        ((6,-6), (12,0,-12), {20,26,28,30,32,34,40})]:
        for old,new in [(short,long),(long,short)]:
            if len(T)+len(new)-len(old)>7:
                continue
            for head in set(T):
                t = head-old[0]
                rest = list(T)
                if not all(t+i in rest for i in old):
                    continue
                for k in old:
                    rest.remove(t+k)
                if any((y-t)%60 in bad for y in rest):
                    continue
                word = sort(rest+[t+i for i in new])
                if word[0]<=24 and word[-1]>=-24 and word[0]-word[-1]<=42:
                    yield word

@lru_cache(None)
def words(i):
    Q = deque([I[i]])
    seen = {I[i]:None}
    while Q:
        T = Q.popleft()
        for U in moves(T):
            if U not in seen:
                seen[U] = T
                Q.append(U)
    return seen

@lru_cache(None)
def h(k):
    if k<0:
        return h(-k)+int(k%60 in {60-j for j in P})-int(k%60 in P)
    if k>60:
        return h(60-k)
    return int(k in (0,60))-int(k in (2,12,20,30,40,48,58))

def cost(A,B,d):
    return -sum(h(d+x-y) for x in A for y in B)

@lru_cache(None)
def order(i,j,d):
    return sum(int((d+x-y)%60 in P)-int((y-x-d)%60 in P)
               for x in I[i] for y in I[j])

def sign(i,j,d):
    # Signs immediately to the right on the imaginary axis.
    neg = sum((d+x-y)%30 < r or (d+x-y)%30 >= 30-r
              for x in I[i] for y in I[j] for r in (2,10,12))
    return (-1)**neg

@lru_cache(None)
def vertices():
    m = [sum((z(k) for k in T),zero) for T in I]
    masses = {m[j]:j for j in particles}
    check(len(masses)==8, "mass list")
    V = []
    for i,j in product(particles, repeat=2):
        if i>j:
            continue
        for u in range(1,29):
            for v in range(1,30-u):
                k = masses.get(m[i]*z(u)+m[j]*z(-v))
                if k:
                    V.append((i,j,k,u,v,order(i,j,u+v)))
    return V

def regular(i,j,d):
    for A in words(i):
        for B in words(j):
            if cost(A,B,d)<=0:
                return A,B
    raise ArithmeticError(("regularity",i,j,d))

def check_seeds(verbose=True):
    V = vertices()
    full = {(i,j,k,u,v) for i,j,k,u,v,o in V if o==1}
    check(len(V)==128 and len(full)==66, "vertices")
    check({(i,j,u+v) for i,j,k,u,v in full}==
          {(i,j,d) for i in particles for j in particles if i<=j
           for d in range(1,30) if order(i,j,d)==1 and sign(i,j,d)==1}, "all direct simple poles")
    for i in particles:
        check(sort(-k for k in I[i]) in words(i), ("inversion",i))
        for j in particles:
            check(order(i,j,0)==0 and sign(i,j,0)==(-1)**int(i==j), "statistics")
    covered = set()
    for i,j,k,u,v in sorted(full):
        if j>k:
            continue
        d = u+v
        A = I[i]
        B = I[j] if (i,j,k)!=(2,2,2) else (12,0,-12)
        C = sort([x+u for x in A]+[y-v for y in B])
        check(B in words(j) and C in words(k) and cost(A,B,d)==1, ("seed",i,j,k))
        left,right = regular(i,j,30+d),regular(i,j,30-d)
        if verbose:
            chain = [C]
            while words(k)[chain[-1]] is not None:
                chain.append(words(k)[chain[-1]])
            print(f"{i}{j}->{k}  {u}+{v}   path:", *chain, "regular +/-:",left,right)
        # c,a -> b with c at +v, a at -(30-d).
        # c,b -> a with c at +u, b at -(30-d).
        for l,n,p,q,r in [(i,j,k,u,v),(k,i,j,v,30-d),(k,j,i,u,30-d)]:
            covered.add((l,n,p,q,r) if l<=n else (n,l,p,r,q))
    check(covered==full, ("crossing enumeration",full-covered,covered-full))
    if verbose:
        print("OK  words", [len(words(i)) for i in particles])
        print("OK  27 unordered triples, 66 direct simple poles, including all crossed labels")
        print("Integer-angle mass vertices by S order:", sorted(Counter(t[-1] for t in V).items()))
    return full

if __name__=="__main__":
    check_seeds()
