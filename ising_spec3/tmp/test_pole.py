"""Arb bounds for division on the two physical sheets at large real rapidity."""
import windows as w
from flint import arb as a, arb_poly as P, ctx
from functools import cache
ctx.prec=380
z=P([0,1])
one=P([1])
zero=P([])
rho=a(1)/170
def m(i,j=1):
    return w.val(w.r(i,j))
def norm(p):
    return sum(abs(p[k])*rho**k for k in range(p.degree()+1))
def unit(p):
    return 2*abs(p[0])-norm(p)
def determinant(rows):
    @cache
    def minor(cols):
        if not cols:return 1
        row=rows[-len(cols)]
        return sum(((-1)**i*row[k]*minor(cols[:i]+cols[i+1:])
                    for i,k in enumerate(cols) if row[k].degree()>=0),row[0]*0)
    return minor(tuple(range(len(rows))))
def res(f,g):
    s,t=len(f)-1,len(g)-1
    Z0=f[0]*0
    rows=[[Z0]*k+f+[Z0]*(t-1-k) for k in range(t)]
    rows+=[[Z0]*k+g+[Z0]*(s-1-k) for k in range(s)]
    return determinant(rows)
def aaa(i,jmax):
    R=m(i)
    # P_n in t=E2.  E1=R+z, E3=zt/(1+Rz), multiply P_n by (1+Rz)^n.
    W=1+R*z
    U=W*(R+z)
    rows=[[3*one],[U],[U**2,-2*W**2]]
    for j in range(3,jmax+1):
        f=[U*v for v in rows[-1]]
        f+=[zero]*(j//2+1-len(f))
        for k,v in enumerate(rows[-2]):f[k+1]-=W**2*v
        for k,v in enumerate(rows[-3]):f[k+1]+=z*W**2*v
        rows.append(f)
    def eq(j):
        f=rows[j].copy()
        f[0]-=W**j*(m(i,j)+z**j)
        return f
    return res(eq(7),eq(jmax))


from flint import acb as C, acb_poly as CP, acb_mat
from math import ceil,log2
@cache
def roots(N):
    return [(C(2*k)/N).exp_pi_i() for k in range(N)]
def transform(vals):
    N=len(vals)
    if N==1:return vals
    x,y=transform(vals[::2]),transform(vals[1::2])
    p=[v*t for v,t in zip(roots(N),y)]
    return [u+v for u,v in zip(x,p)]+[u-v for u,v in zip(x,p)]
def resultant(f,g):
    s,t=len(f)-1,len(g)-1
    rows=[[0]*k+f+[0]*(t-1-k) for k in range(t)]
    rows+=[[0]*k+g+[0]*(s-1-k) for k in range(s)]
    return acb_mat(rows).det()
def certify(fn,degree,order):
    N=2**ceil(log2(degree+1))
    vals=[fn(t*rho) for t in roots(N)]
    h=transform(vals)
    coeffs=[h[-k].real for k in range(N)]
    assert all(0 in t.imag for t in h)
    assert all(0 in coeffs[i] for i in range(order))
    assert all(0 in coeffs[i] for i in range(degree+1,N))
    least=next((k for k,x in enumerate(coeffs) if 0 not in x),None)
    if least!=order:print("first",least,order,flush=True)
    u=P(coeffs[least:degree+1])
    for k in range(6):
        q=sum(abs(u[j]/u[0]) for j in range(1,u.degree()+1))
        if q<1:
            return k,q.str(7)
        u=u/u[0] if hasattr(u,'__truediv__') else u*(1/u[0])
        t=u*P([(-1)**j*u[j] for j in range(u.degree()+1)])
        u=P(t.coeffs()[::2])
    raise ArithmeticError(q)
def mixed(i,h,b=1,c=1):
    # Target b,i. Alternative c,c,h. r^th powers on the two c legs.
    R,A,B2,C2=m(i),m(b),m(h)**2,m(c)**2
    def F(z):
        X=CP([0,1])
        u=R+A*z-X
        d=(A+R*z)*X-B2*z
        y=C2*z*X*u
        p,q=CP([2]),u
        fs=[]
        for j in range(2,12):
            p,q=q,(d*u if j%2==0 else u)*q-y*p
            if j in (7,11):
                f=(m(c,j)/m(c)**j)*q+d**(j//2)*((m(h,j)/m(h)**j)*X**j-m(i,j)-m(b,j)*z**j)
                assert f.degree()<=j+j//2
                fs.append([f[k] for k in range(j+j//2+1)])
        return resultant(*fs)
    return certify(F,320,30)


def four(i,b=1):
    R,A=m(i),m(b)
    def F(z):
        W=A+R*z
        t=(R+A*z)*W
        X=CP([0,1])
        rows=[[CP([4])],[CP([t])],[t**2-2*X],[t**3-3*t*X,CP([3])]]
        for j in range(4,14):
            row=[CP([]) for _ in range(j//3+1)]
            for l,v in enumerate([t,-X,1,-z]):
                for n,c in enumerate(rows[-l-1]):row[n+int(l>=2)]+=v*c
            rows.append(row)
        for j in (7,11,13):rows[j][0]-=W**j*(m(i,j)+m(b,j)*z**j)
        fs=[]
        for j,degree in [(11,9),(13,11)]:
            f=res(rows[7],rows[j])
            assert all(0 in f[l] for l in range(degree+1,f.degree()+1))
            fs.append([f[k] for k in range(degree+1)])
        return resultant(*fs)
    return certify(F,11*68+9*84-2*9*11,0)



