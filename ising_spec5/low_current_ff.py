"""Low Ising densities, contact classes and stress tensor overlaps over Q."""
from functools import cache
from math import factorial
from fractions import Fraction as F
import sympy as sp

b=F(1,16)
# L_{-p_1} ... L_{-p_k} |h>. Representatives follow ising_currents.tex.
J={
    7:{(2,)+(1,)*4+(2,):-2049,(2,1,1,2,2):1720},
    11:{(2,)+(1,)*8+(2,):-28893, (2,)+(1,)*6+(2,2):-315920,
        (2,)+(1,)*4+(2,1,1,2):700000},
    13:{(2,)+(1,)*10+(2,):10056237, (2,)+(1,)*8+(2,2):3905224,
        (2,)+(1,)*6+(2,1,1,2):-65132928, (2,)+(1,)*4+(2,1,1,2,2):45964800}
}

def add(v,w,c=1,left=()):
    if c:
        for t,a in w.items():
            t=left+t
            v[t]=v.get(t,F(0))+c*a
            if not v[t]:
                del v[t]

@cache
def action(h,k,w):
    if k<0:
        return {(-k,)+w:F(1)}
    if k==0:
        return {w:h+sum(w)}
    if k>sum(w):
        return {}
    a,w=w[0],w[1:]
    out={}
    add(out,action(h,k,w),left=(a,))
    add(out,action(h,k-a,w),k+a)
    if k==a:
        add(out,{w:F(k**3-k,24)})
    return out

def apply(h,k,v):
    out={}
    for w,c in v.items():
        add(out,action(h,k,w),c)
    return out

@cache
def pairing(h,x,y):
    if not x:
        return F(not y)
    return sum((v*pairing(h,x[1:],w) for w,v in action(h,x[0],y).items()),F(0))

def dot(h,v,w):
    return sum((c*d*pairing(h,x,y) for x,c in v.items() for y,d in w.items()),F(0))

def partitions(n,upper):
    if n==0:
        yield ()
    for k in range(min(n,upper),0,-1):
        for w in partitions(n-k,k):
            yield (k,)+w

@cache
def B(w,l):
    if l<0:
        return {}
    if not w:
        return {(1,)*l:F(1,factorial(l))}
    a,v=w[0],w[1:]
    out={}
    add(out,B(v,l-a),left=(a,))
    add(out,B(v,l),sum(v)-l+(a-1)*b)
    return out

def check_kernel(s,j):
    target={}
    for w,c in j.items():
        assert sum(w)==s+1
        add(target,B(w,s),c)
    assert all(sum(w)==s for w in target)
    vectors=[{(1,)+w:F(1)} for w in partitions(s-1,s-1)]
    n=len(vectors)
    vectors.append(target)
    # Use integer scaling and fraction-free elimination on the exact Gram matrix.
    mat=sp.Matrix([[dot(b,v,w) for w in vectors] for v in vectors])
    assert mat==mat.T
    r=mat[:n,:n].to_DM().rank()
    r2=mat.to_DM().rank()
    assert r==r2 and mat[n,n]!=0
    print(f"s={s}  number of derivative words={n}  ranks={r},{r2}")

def check_overlap(s,j):
    u={(1,)*s+(2,):F(1)}
    v={}
    for k in range(-1,s+2):
        add(v,apply(F(0),k,j),F((-1)**(k+1),factorial(k+1)),(1,)*(k+1))
    assert all(sum(w)==s+2 for w in v)
    a=c=d=F(0)
    for k in range(s+3):
        den=factorial(k)**2
        a+=dot(F(0),u,u)/den
        c+=dot(F(0),u,v)/den
        d+=dot(F(0),v,v)/den
        u,v=apply(F(0),1,u),apply(F(0),1,v)
    assert a==F(factorial(2*s+3),24) and d>0
    ratio=c*c/(a*d)
    assert F(944,1000)<ratio<F(946,1000)
    print(f"s={s}  G00={a}, G01={c}, G11={d}, squared overlap={ratio}")

if __name__=="__main__":
    for s,j in J.items():
        check_kernel(s,j)
        check_overlap(s,j)
    # m_2^2=(3+sqrt(5))/2; the bound at a mean of 5/2 is > 7%.
    assert F(2236,1000)**2<5
    assert (F(3,2)+F(2236,2000)-F(5,2))/(F(1,2)+F(2236,2000))>F(7,100)
    print("Three critical kernels and all three overlap bounds passed.")
