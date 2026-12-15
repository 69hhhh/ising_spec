"""Triangular construction in the universal c=1/2 vacuum, then projection.
Words (a,b,...) stand for L_-a L_-b ... |0>. No null relations in solve().
"""
from functools import lru_cache
from math import comb, factorial
from fractions import Fraction as Q
import heapq

N = {(2,2,2):64,(3,3):93,(4,2):-264,(6,):-108}

def check(ok, message):
    if not ok:
        raise ArithmeticError(message)

def push(d, key, val):
    x = d.get(key,0)+val
    if x:
        d[key]=x
    elif key in d:
        del d[key]

@lru_cache(3000)
def order(w):
    """Sort by [L_-a,L_-b]=(b-a)L_(-a-b)."""
    for j in range(len(w)-1):
        a,b=w[j:j+2]
        if a<b:
            out=dict(order(w[:j]+(b,a)+w[j+2:]))
            for v,c in order(w[:j]+(a+b,)+w[j+2:]):
                push(out,v,(b-a)*c)
            return tuple(out.items())
    return ((w,1),)

def diff(w):
    for j,a in enumerate(w):
        for v,c in order(w[:j]+(a+1,)+w[j+1:]):
            yield v,(a-1)*c

@lru_cache(None)
def field(a):
    """N_(-a) 1 = translation^(a-1) N / (a-1)! in VOA indexing."""
    if a==1:
        return tuple(N.items())
    out={}
    for w,b in field(a-1):
        for v,c in diff(w):
            push(out,v,b*c)
    check(all(x%(a-1)==0 for x in out.values()),'divided power')
    return tuple((v,x//(a-1)) for v,x in out.items())

@lru_cache(20000)
def prepend(a,w):
    if not w or a>=w[0]:
        return (((a,)+w,1),)
    b=w[0]
    out={(b,)+v:c for v,c in prepend(a,w[1:]) if v[0]<=b}
    for v,c in prepend(a,w[1:]):
        if v[0]>b:
            for u,x in prepend(b,v):
                push(out,u,c*x)
    for v,c in prepend(a+b,w[1:]):
        push(out,v,(b-a)*c)
    return tuple(out.items())

@lru_cache(260)
def apply_field(i,w):
    if not w:
        return dict(field(i)) if i else {}
    a,tail=w[0],w[1:]
    out={}
    for v,x in apply_field(i,tail).items():
        for u,c in prepend(a,v):
            push(out,u,c*x)
    for v,x in apply_field(i+a,tail).items():
        push(out,v,(5*(a-1)-i)*x)
    return out

def act(w):
    row=apply_field(0,w)
    check(all(c%5==0 for c in row.values()),'integral derivation')
    return {v:c//5 for v,c in row.items()}

def solve(s,prime=None,action=act,*,partial=None):
    """Rational representative, or modular residue for s=prime+2.

    Optional empty dict partial collects the solved words before the last pivot.
    Its contents are meaningful only on successful return.
    """
    check(s>0 and s%2==1,'odd spin')
    if prime:
        check(s==prime+2 and prime>=5,'wrong prime')
    top=(2,)*((s+1)//2)
    J={} if partial is None else partial
    check(not J, 'partial must be empty')
    J[top]=1 if prime else Q(1)
    pending={}
    todo=[]
    def add(w,x):
        if w not in pending:
            heapq.heappush(todo,(-len(w),tuple(-k for k in w)))
        pending[w]=pending.get(w,0)+x
        if prime:
            pending[w]%=prime
    for w,x in action(top).items():
        add(w,x if prime else Q(x))
    while todo:
        _,key=heapq.heappop(todo)
        w=tuple(-j for j in key)
        b=pending.pop(w)
        if not b:
            continue
        a=w[0]
        if prime:
            k=(prime+3)//2
            if (len(w),w)<(4,(k,k,3,2)):
                return 0
        if len(w)==1 or a>w[1]:
            v=(a-1,)+w[1:]
            pivot=(a-2)*v.count(a-1)
            if prime and pivot%prime==0:
                check(w==(prime+2,2,2,2),('unexpected',w))
                k=(prime+3)//2
                unit=128*(-1)**(k-1)*factorial(prime-1)*pow(factorial(k-2)**2,-1,prime)
                add((k,k,3,2),b*384*pow(unit,-1,prime))
                continue
            q=b*pow(pivot,-1,prime)%prime if prime else b/pivot
            for u,c in diff(v):
                if u!=w:
                    add(u,-q*c)
        else:
            if 3 not in w or 2 not in w:
                return None
            v=list(w)
            v.remove(2)
            v.remove(3)
            v=tuple(v)
            if len(v)<2 or v[0]!=v[1] or v[0]==2:
                return None
            check(v not in J,('duplicate',v))
            d=sum(i-2+(i>=4) for i in v)-1
            if prime and d==prime:
                return -b*pow(64*6,-1,prime)%prime
            q=-b*pow(64*6*d,-1,prime)%prime if prime else -b/(64*6*d)
            J[v]=q
            add(w,b)
            for u,c in action(v).items():
                add(u,q*c)
    return 0 if prime else J

def test_pair(J):
    """Evaluate the two-fermion symbol at +1,-1."""
    from higher_kernel_ff import modes
    value=Q(0)
    for w,x in J.items():
        for mask,y in modes(False,w).items():
            if mask.bit_count()==2:
                a=(mask & -mask).bit_length()//2-1
                b=mask.bit_length()//2-1
                value+=x*y*(-1)**a/(4**len(w)*factorial(a)*factorial(b))
    return value

if __name__=="__main__":
    import sys
    for s in map(int,sys.argv[1:]):
        J=solve(s)
        if J:
            print(s,len(J),test_pair(J),flush=True)
        else:
            print(s,None,flush=True)
