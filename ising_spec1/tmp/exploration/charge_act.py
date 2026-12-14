from chiral_variation import *
from ratio_charge import J,words
from math import comb
@cache
def L(n,i):
    # L_i mapping NS level n -> n-i
    if n<0 or n-i<0:raise ValueError('negative')
    if i>0:return L(n-i,-i).T
    if i==0:return n*S.eye(len(x(n)))
    return move('NS',n,-i)
def binom(n,k):
    return comb(n,k) if n>=0 else (-1)**k*comb(k-1-n,k)
@cache
def Y(n,m,v):
    # from n to m, ordinary Y(v,1)
    if m<0 or n<0:raise ValueError('negative')
    Z=S.zeros(len(x(m)),len(x(n)))
    if not v:return S.eye(len(x(n))) if m==n else Z
    k=w=v[0];z=v[1:]
    if k==1:return (m-n-sum(z))*Y(n,m,z)
    for j in range(-m,-1):
        r=binom(-j-2,k-2)
        if r:Z+=r*L(m+j,j)*Y(n,m+j,z)
    for j in range(-1,n+1):
        r=binom(-j-2,k-2)
        if r:Z+=r*Y(n-j,m,z)*L(n,j)
    return Z
@cache
def residue(n):
    return sum((k*Y(n,n+7,v) for k,v in zip(J,words) if k),S.zeros(len(x(n+7)),len(x(n))))
def gram0(n):
    m=S.eye(len(x(n)))
    g=m
    for i in range(n):
        m=L(n-i,1)*m/(i+1)
        g=g+m.T*m
    return g
def charge(n):
    u=c(n)
    v=-R(1,128)*residue(n)*u
    for k in range(7):u=L(n+k,-1)*u
    h=gram0(n+7)
    g,r,t=u.T*h*u,u.T*h*v,v.T*h*v
    check(r==r.T)
    a=g[0,0]/gram(n)[0,0]
    check(g==a*gram(n))
    return r/a,t/a
@cache
def gram(n):return c(n).T*gram0(n)*c(n)
def run(n):
    import mpmath as mp
    mp.mp.dps=52
    def m(M):return mp.matrix(M.tolist())
    g,h=matrices(n)
    Q,T=charge(n)
    print('mean, second',Q[0,0]/g[0,0],T[0,0]/g[0,0],flush=True)
    b=mp.cholesky(m(g))**-1
    e,u=mp.eigsy(b*m(h)*b.T)
    U=b.T*u
    q=U.T*m(Q)*U;tt=U.T*m(T)*U
    for i in range(min(len(e),6)):
        print('level',n,'ritz',i,'lambda',float(e[i]),'mean',float(q[i,i]),'sd',mp.nstr(mp.sqrt(tt[i,i]-q[i,i]**2),6),flush=True)
    print(mp.nstr(q[:min(4,len(e)),:min(4,len(e))],7),flush=True)
    return g,h,Q,T
if __name__=='__main__':
    import time
    for n in [2,8,12,14,16]:
        t0=time.time()
        run(n)
        print('time',time.time()-t0,flush=True)


