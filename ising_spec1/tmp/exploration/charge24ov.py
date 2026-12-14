"""Rational seventh-charge Gram test on the first two mass shells."""
import virasoro  # expose the existing local python-flint installation
from flint import fmpq_mat, fmpq
from chiral_variation import S, R, c, x, move, matrices, cache, check
from ratio_charge import J,words
from math import comb, factorial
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
    k=v[0];z=v[1:]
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
    u=L(n+7,-1)*u
    v=L(n+7,-1)*v
    h=gram0(n+8)
    g,r,t=u.T*h*u,u.T*h*v,v.T*h*v
    check(r==r.T)
    a=g[0,0]/gram(n)[0,0]
    check(g==a*gram(n) and a==factorial(2*n+15)//factorial(2*n-1))
    return r/a,t/a
@cache
def gram(n):return c(n).T*gram0(n)*c(n)

def integral_trial(X,rhs):
    def mat(M):
        return fmpq_mat(M.rows,M.cols,[fmpq(int(u.p),int(u.q)) for u in M])
    x=mat(X).solve(mat(rhs))
    z=max(abs(x[i,0]) for i in range(X.rows))
    return S.Matrix([int((x[i,0]*10**75/z).floor()) for i in range(X.rows)])

def witness(n=24):
    g,h=matrices(n)
    check(n==24 and g.rows==87 and len(x(n+8))==276 and g==gram(n))
    Q,T=charge(n)
    check(Q[0,0]/g[0,0]==R(15773,23040))
    check(T[0,0]/g[0,0]==R(25107941039,50606899200))
    print('charge Gram matrices',n,g.rows,len(x(n+8)),flush=True)
    massfactor=(R('11.00112')+R(1,24))*R(8,15)
    for i,center in enumerate(['.72478146','-.01542786']):
        r=R(center)
        X=T-2*r*Q+r*r*g
        # Solve in rationals. Certificate verified by multiplication.
        rhs=g[:,:1]
        v=integral_trial(X,rhs)
        den0=(v.T*g*v)[0]
        check(den0>0)
        print("overlap",float((g[0,:]*v)[0]/S.sqrt(g[0,0]*den0)),flush=True)
        if i==0: va=v
        else:
            print("v_a.v_b",float((va.T*g*v)[0]/S.sqrt(den0*(va.T*g*va)[0])),flush=True)
        dev=(v.T*X*v)[0]/den0
        mass=massfactor*(v.T*h*v)[0]/den0
        print('center',r,'squared signal norm',float(dev),'upper mass squared',float(mass),flush=True)
        print('center diff',float((v.T*Q*v)[0]/den0-r),flush=True)
        print('RMS error',float(dev)**.5,'trial mass upper',float(mass)**.5,flush=True)
        bias=(v.T*Q*v)[0]/den0-r
        delta,eps,top=map(R,[('.00003123','.000000013','5.33658'),
                            ('.000002378','.000000006','8.63701')][i])
        check(bias**2<=dev<delta**2 and abs(bias)<eps and 0<mass<top**2)
    print('All trial estimates verified by rational arithmetic.')

def bounds():
    a,b=map(R,['.72478146','-.01542786'])
    l,m,t=map(R,['5.32729','8.385','8.78'])
    sa,sb=R('5.33658')**2,R('8.63701')**2
    p=(m**2-sa)/(m**2-l**2)
    ea,eb=map(R,['.0000016','.0000033'])
    check(p>R('.99763') and
          (ea-R('.000000013'))**2*p>(1-p)*R('.00003123')**2)
    check(a-ea>R('.72477'))
    s=R('.000002378')**2/(R('.72477')-b)**2
    q=(t**2-sb-s*(t**2-l**2))/(t**2-m**2)
    check(s<R('1.04e-11') and q>R('.3673') and
          (eb-R('.000000006'))**2*q>(1-q)*R('.000002378')**2)
    print('A weight lower, contaminating A upper, B weight lower:',*[float(i) for i in (p,s,q)])
    lo,hi=map(R,['.0212816','.0212909'])
    check(lo<(-b-eb)/(a+ea)<(-b+eb)/(a-ea)<hi)
    def F(u):return -1+7/u**2-14/u**4+7/u**6
    def G(u):return -1/(1-7*u**2+14*u**4-7*u**6)
    check(F(R('1.618016'))<lo<hi<F(R('1.618052')))
    check(G(R('1.61809'))<lo<hi<G(R('1.61798')))
    print('Both implications checked. Nonvanishing of the residues is NOT assumed in the charge estimates.')
if __name__=='__main__':
    witness()
    bounds()

