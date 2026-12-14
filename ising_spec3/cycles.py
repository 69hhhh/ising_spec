"""Exact sign certificates. Standard Python, no floating-point comparisons."""
from fractions import Fraction as Q
from math import factorial
from itertools import combinations
from functools import cache

def atan_bounds(n):
    a=sum((-1)**i*Q(1,(2*i+1)*n**(2*i+1)) for i in range(12))
    return a,a+Q(1,25*n**25)

x,y=atan_bounds(5)
v,w=atan_bounds(239)
lo,hi=16*x-4*w,16*y-4*v
assert Q('3.14159265358979')<lo<hi<Q('3.14159265358980')
scale=10**9

@cache
def sine(h):
    h=min(h,30-h)
    assert 0<=h<=15
    if h in (0,15):return (Q(h//15),)*2
    # On [0, pi/2], sin is increasing. Use the shorter rational enclosure.
    L=Q('3.14159265358979')*h/30
    U=Q('3.14159265358980')*h/30
    def t(s,n):
        return sum((-1)**i*s**(2*i+1)/factorial(2*i+1) for i in range(n))
    return Q((t(L,10)*scale)//1,scale),Q((t(U,11)*scale)//1+1,scale)

def positive(rows):
    # Sum w/(X+a) over the rows; check coefficients after clearing denominators.
    out=[Q(0)]*len(rows)
    for i,(w,a) in enumerate(rows):
        p=[w]
        for j,(_,b) in enumerate(rows):
            if j!=i:p=[x+b*y for x,y in zip([0]+p,p+[0])]
        out=[x+y for x,y in zip(out,p)]
    assert min(out)>0,(rows,out)
    return min(out)

def certificate():
    mirror={7,13}
    compare=[(-sine(j)[1],sine(j)[0]**2) for j in mirror]
    nums=[]
    for n in (4,6):
        cnt=0
        for idx in combinations(range(15),n):
            if any(sum((-1)**j for j in idx if j%k==t)!=0
                   for k in (3,5) for t in range(k)): continue
            cnt+=1
            for d in (0,1):
                # self-reflecting orbits, possible overlap at reflected edges
                if not (d==0 and 0 in idx):
                    C={min(d+2*j,30-d-2*j) for j in idx}
                    if C not in ({1,11},mirror):
                        rows=[(sine(h)[0]/(1+(h==15)),sine(h)[1]**2) for h in C]
                        nums.append(positive(rows+compare))
                # d<offset<d+1: the reflected orbit is disjoint
                rows=[]
                for j in idx:
                    a,b=sine(d+2*j),sine(d+2*j+1)
                    s=min(a[0],b[0]); S=max(a[1],b[1])
                    if s>0:rows.append((s,S*S))
                nums.append(positive(rows+compare))
        print("length",n,"directed cycles",cnt)
        assert cnt==8
    print("strict polynomial comparisons",len(nums))
    assert min(nums)>Q(1,10**8)
    print("All numerator coefficients > 1e-8: PASS")
    print("Any nontrivial column dominates a reflected four-zero kernel: PASS")

if __name__=='__main__':
    if not __debug__: raise RuntimeError('checks require Python without -O')
    certificate()
