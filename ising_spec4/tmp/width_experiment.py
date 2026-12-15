"""Interval certificates for a joint neighbourhood of the physical charge data.

A floating point QR only selects rows. The proof uses solely the Arb inclusion
norm ||I-CM||_inf < 1 on the selected square submatrices, with C the interval
enclosure of an inverse at the midpoint.  Parameter widths affect every entry.
"""
from collections import Counter
from itertools import combinations_with_replacement
from math import comb
from events import arb, rows, ctx
from flint import arb_mat
import numpy as np
from scipy.linalg import qr

ctx.prec = 384
m = rows(1)
spins = (7,11)
qref = {j:rows(j) for j in spins}
upper_pairs = ("AA", "AA", "AA", "AB", "AC", "BB", "AF", "DD")
one = {(0,0):arb(1)}
x, y = {(1,0):arb(1)}, {(0,1):arb(1)}


def scaled(k,f=one):
    return {a:k*v for a,v in f.items()}


def add(*args):
    out = {}
    for f in args:
        for t,c in f.items():
            out[t] = out.get(t,0)+c
    return {k:v for k,v in out.items() if not v.is_zero()}


def mul(*args):
    out = one
    for f in args:
        acc = {}
        for (i,j),v in out.items():
            for (a,b),u in f.items():
                t = i+a,j+b
                acc[t] = acc.get(t,0)+u*v
        out = acc
    return out


def power(f,d):
    return mul(*([f]*d))


def ps(el,d):
    # Newton sums for roots with the supplied elementary functions.
    p = [scaled(len(el))]
    for r in range(1,d+1):
        terms = [scaled((-1)**(j-1),mul(e,p[r-j]))
                 for j,e in enumerate(el,1) if j<r]
        if r<=len(el):
            terms.append(scaled((-1)**(r-1)*r,el[r-1]))
        p.append(add(*terms))
    return p[-1]


def polys(t,i,rad):
    M,N = m[i]+rad,m[i]+rad
    def c(k,r):
        return (qref[r][k]+rad)/m[k]**r
    def u(r):
        return qref[r][i]+rad
    def diff(const,var):
        return add(scaled(const),scaled(-1,var))
    if len(t)==2:
        a,b=t
        z=diff(M,x)
        return [add(scaled(m[a]**2,z),scaled(m[b]**2,x),scaled(-N,mul(x,z))),
                add(scaled(c(a,7),power(x,7)),scaled(c(b,7),power(z,7)),scaled(-u(7)))]
    if len(t)==3 and len(set(t))==3:
        z = diff(M,add(x,y))
        a,b,k = t
        inv = add(scaled(m[a]**2,mul(y,z)),scaled(m[b]**2,mul(x,z)),
                  scaled(m[k]**2,mul(x,y)),scaled(-N,mul(x,y,z)))
        return [inv]+[add(scaled(c(a,r),power(x,r)),scaled(c(b,r),power(y,r)),
                          scaled(c(k,r),power(z,r)),scaled(-u(r))) for r in spins]
    if len(t)==3:
        # a,a,b: x is the single b, P is the product of the two a components.
        a=Counter(t).most_common()[0][0]
        b=t.replace(a,'',2)
        assert len(b)==1 and not (N*M-m[b]**2).contains(0)
        S = diff(M,x)
        denom = add(scaled(N,x),scaled(-m[b]**2))
        numer = scaled(m[a]**2,mul(S,x))
        functions = []
        for r in spins:
            h=(r-1)//2
            # The leading coefficient of x^r cancels identically for a=b.
            top = power(S,r)
            if a==b:
                top.pop((r,0))
                base = scaled(c(a,r),top)
            else:
                base = add(scaled(c(a,r),top),scaled(c(b,r),power(x,r)))
            f = mul(add(base,scaled(-u(r))),power(denom,h))
            for k in range(1,h+1):
                fac = r*comb(r-k,k)//(r-k)
                assert fac*(r-k)==r*comb(r-k,k)
                f = add(f,scaled((-1)**k*fac*c(a,r),
                        mul(power(S,r-2*k),power(numer,k),power(denom,h-k))))
            functions.append(f)
        # Both light cone totals have the same interval. Include reciprocal equations.
        for f in functions[:]:
            d=max(k for k,_ in f)
            functions.append({(d-k,0):v*m[b]**(2*k) for (k,_),v in f.items()})
        return functions
    assert t in ("AAAA","AAAB")
    fs=[]
    for r in spins:
        h=(r-1)//2
        if t=="AAAA":
            direct = [scaled(M),x,scaled(N,y),y]
            reverse = [scaled(N,y),mul(x,y),scaled(M,power(y,2)),power(y,3)]
            f=add(scaled(c("A",r),ps(direct,r)),scaled(-u(r)))
            g=add(scaled(c("A",r),ps(reverse,r)),scaled(-u(r),power(y,r)))
            assert min(j for _,j in g)>=r-h
            fs.extend([f,{(k,j-(r-h)):v for (k,j),v in g.items()}])
        else:
            b2=m["B"]**2
            dn=add(scaled(N,x),scaled(-b2))
            S=diff(M,x)
            direct=[mul(x,S),mul(y,x,dn),mul(y,power(x,3))]
            reverse=[mul(y,dn),mul(S,power(x,2),y),mul(power(x,3),power(y,2))]
            f=add(scaled(c("A",r),ps(direct,r)),
                  scaled(c("B",r),power(x,2*r)),scaled(-u(r),power(x,r)))
            g=add(scaled(c("A",r),ps(reverse,r)),scaled(c("B",r)*b2**r,power(y,r)),
                  scaled(-u(r),power(mul(x,y),r)))
            assert min(k for k,_ in f)>=r-h and min(j for _,j in g)>=r-h
            fs.extend([{(k-(r-h),j):v for (k,j),v in f.items()},
                       {(k,j-(r-h)):v for (k,j),v in g.items()}])
    return fs


def generate(fs,t):
    if len(t)==2 or (len(t)==3 and len(set(t))!=3):
        assert all(v==0 for f in fs for u,v in f)
        w=sum(max(k for k,j in f) for f in fs[:2])-1
        e=0
        low=0
    elif t=="AAAA":w,e,low=7,7,0
    elif t=="AAAB":w,e,low=22,8,5
    else:w,e,low=19,19,0
    col={(k,j):None for k in range(w+1) for j in range(e+1) if low<=k+j<=w}
    col={a:k for k,a in enumerate(col)}
    rr=[]
    for f in fs:
        for u in range(w+1):
            for v in range(e+1):
                if all((k+u,j+v) in col for k,j in f):
                    rr.append({col[k+u,j+v]:val for (k,j),val in f.items()})
    return rr,len(col)


def pivots(rr,n):
    if len(rr)==n:return list(range(n))
    mat=np.zeros((len(rr),n))
    for i,row in enumerate(rr):
        for j,v in row.items():mat[i,j]=float(v.mid())
    for _ in range(6):
        mat/=np.maximum(abs(mat).max(axis=1,keepdims=True),1e-250)**0.5
        mat/=np.maximum(abs(mat).max(axis=0,keepdims=True),1e-250)**0.5
    return list(qr(mat.T,pivoting=True,mode='r')[1][:n])


def verify(t,i,rad):
    if len(t)==1:
        assert not ((m[i]+rad)**2-m[t]**2).contains(0)
        return 1,arb(0)
    rr,n=generate(polys(t,i,rad),t)
    ab=pivots(rr,n)
    assert len(ab)==n
    B=arb_mat([[rr[k].get(j,0) for j in range(n)] for k in ab])
    C=B.mid().inv()
    U=C*B
    V=arb_mat([[abs(U[i,j]-int(i==j)).upper() for j in range(n)] for i in range(n)])
    vec=arb_mat([[1]]*n)
    for _ in range(12):
        vec=V*vec
    err=[a.root(12) for a in vec.entries()]
    assert all(a.is_finite() for a in err)
    return n,max(a.upper() for a in err)


def testall(exp,verbose=True):
    rad=arb(0,arb(10)**(-exp))
    for i,j in combinations_with_replacement(m,2):
        a=(qref[7][i]+rad)/(m[i]**7)
        b=(qref[7][j]+rad)/(m[j]**7)
        assert not a.contains(0) and (i==j or not (a-b).contains(0))
    count=0; worst=arb(0)
    for i,pair in zip(m,upper_pairs):
        gap=sum(m[a] for a in pair)
        for n in range(1,5):
            for t in map(''.join,combinations_with_replacement(m,n)):
                if t in (pair,i) or sum(m[a] for a in t)>gap:continue
                assert sum(m[a] for a in t)<gap
                size,err=verify(t,i,rad)
                if verbose and n>=2:print(i,t,size,err.str(4),flush=True)
                worst=max(worst,err)
                count+=1
    assert count==66
    print("Entries +/- 1e-%d. Max residual bound %s."%(exp,worst.str(6)),flush=True)
    assert worst<1


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    testall(12)
