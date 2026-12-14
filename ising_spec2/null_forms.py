"""Exact chiral energy transfer. All input states in even NS, levels 24 and 31."""
from mass_matrix import f,Mat,QM,Q,check,fac,forms,arb,ctx,time
from math import comb
from certificate import dec,hmax
from functools import cache
from wick import wick
ctx.prec=160

def dot(a,b):return (a.transpose()*b)[0,0]
def dual(n,v):
    # column for (4^n n!)^2 G_n times v
    def step(n,v,j):
        w=[(4**n*(fac(n+j)//fac(j)))**2*x for x in v]
        if n>2:f.add(w,1,f.L(n-1,1,step(n-1,f.L(n,-1,v),j+1)))
        return w
    return step(n,v,0)
def product(n,V,W):
    return Mat([dual(n,v) for v in V])*Mat(W).transpose()

@cache
def init():
    n=24
    X=Mat([[int(i==j) for j in range(len(f.x(n)))] for i in range(len(f.x(n)))])
    U=[];V=[]
    for v in X.tolist():
        u=f.climb(n,n+7,v)
        w,d=wick(7,n,v)
        U.append(u);V.append(w)
    check(d==4**8*128)
    G=product(31,U,U)
    R=product(31,U,V)
    S=product(31,V,V)
    check(R==R.transpose())
    ref=Mat([[q] for q in f.climb(2,n,f.L(0,2,[1]))])
    G=QM(G);R=R*Q(4**7,d);S=S*Q(4**7,d)**2
    check(dot(ref,R*ref)/dot(ref,G*ref)==Q(15773,23040))
    check(dot(ref,S*ref)/dot(ref,G*ref)==Q(25107941039,50606899200))
    center=[dec('.72478146'),-dec('.01542786')]
    pairs=[];vec=[]
    for r in center:
        J=R-r*G;K=S-r*R-r*J
        w=K.solve(G*ref)
        d0=max(abs(v[0]) for v in w.tolist())
        z=Mat([[int((v[0]*10**75/d0).floor())] for v in w.tolist()])
        check(dot(z,G*ref)>0)
        pairs.append((J,K))
        vec.append(z)

    return G,pairs,vec,Mat(U),Mat(V),center
def col(v):return [int(x[0]) for x in v.tolist()]
def checkmass():
    G,pairs,vec,U,V,center=init()
    g,h,d=forms(24,[col(v) for v in vec],False)
    for i,v in enumerate(vec):
        r=center[i];J,K=pairs[i]
        s=Q(h[i,i],g[i,i]*d)*hmax
        a=dot(v,G*v)
        rms=dot(v,K*v)/a
        print('index',i,'mass squared',float(s),'rms',float(rms)**.5,flush=True)
        ref=Mat([[q] for q in f.climb(2,24,f.L(0,2,[1]))])
        check(dot(v,G*ref)**2>dec('.19')**2*dot(v,G*v)*dot(ref,G*ref))
        check(s<[dec('5.33658'),dec('8.63701')][i]**2)
        check(rms<[dec('.00003123'),dec('.000002378')][i]**2)
def beta(a,b):
    return Q(fac(a)*fac(b),fac(a+b+1))
def M(n,v):
    # rows k, coefficients of x^(n-k) (1-x)^k, unscaled
    V=[v,[n*t for t in v]]
    for j in range(1,n-1):
        V.append(f.climb(n-j,n,f.L(n,-j,v)))
    return Mat(V)
def scale(k):return 1 if k<2 else 4**k*fac(k)
def average(n,a,b):
    return QM([[beta(a+n-k,b+k)/beta(a,b)/scale(k)] for k in range(n)])
def linear_dual(n,v,ws):
    # sum w[k] (D^(k-1) L_(k-1))^T v
    U=[v,[n*t for t in v]]
    for k in range(2,n):
        v=f.L(n+2-k,-1,v)
        U.append(f.L(n-k+1,k-1,v))
    return ws.transpose()*Mat(U)
def mono(n):
    return QM([[Q((-1)**j*comb(k,j),scale(k)) if 0<=(j:=i-n+k)<=k else Q(0) for k in range(n)] for i in range(n+1)])
@cache
def blocks():
    G,pairs,(A,B),U,V,center=init()
    ua=col(U.transpose()*A)
    return M(24,col(A)),M(24,col(B)),dual(31,ua)
def adj2(a,b,A,gg):
    # commutator and central term
    m=mono(24)
    K=m*gg*m.transpose()

    # M_1 v=v
    F=(K*QM([[1] for i in range(25)])).tolist()
    check(sum(q[0] for q in F)==1)
    def integral(i):
        # y=x*t, y<=x
        return 2*sum((-1)**r*comb(b,r)*(2*beta(2*a+1+r,b)/Q(a+i+r+1)-
           beta(2*a+2+r,b)*(Q(1,a+i+r+1)+Q(1,a+i+r+2))) for r in range(b+1))
    c=beta(2*a-1,2*b+3)/24
    u=sum(z[0]*integral(i) for i,z in enumerate(F))
    if a>=24:
        # triangle x+y>1, X=1-x, Y=1-y
        z=Q(0)
        for i in range(1,25):
            for j in range(1,25):
                h=i+j+1
                z+=K[i,j]*sum((-1)**(p+q)*comb(a-i,p)*comb(a-j,q)*Q(
                  fac(p+b)*fac(q+b)*fac(h),fac(p+q+2*b+h+2))
                  for p in range(a-i+1) for q in range(a-j+1))
    else:
        # x y <=1, (1-x)(1-y)<1/4, also xy(1-x)(1-y)<=1/16
        deg=96
        R=QM([[Q(comb(j,i),comb(deg,i)) for i in range(25)] for j in range(deg+1)])
        P=R*K*R.transpose()
        bound=max(P[j,j] for j in range(deg+1))
        z=bound*Q(1,4**(a+b))
    G=init()[0]
    T=Mat([[x] for x in f.climb(2,24,f.L(0,2,[1]))])
    vac=beta(a+b+1,a+b+1)*dot(A,G*T)**2/(24*dot(A,G*A)*dot(T,G*T))
    return (c+u+z+vac)/beta(a,b)**2
def evaluate(a,b):
    G,pairs,(A,B),U,V,center=init()
    ga,gb=dot(A,G*A),dot(B,G*B)
    ma,mb,ua=blocks()
    Bimage=mb.transpose()*average(24,a,b)
    e1=G*Bimage
    z1=dot(Bimage,e1)/gb
    aa=linear_dual(31,ua,average(31,a,b)).transpose()
    e2=U*aa
    check(dot(A,e1)==dot(B,e2))
    z2=adj2(a,b,A,ma*G*ma.transpose()*(Q(1)/ga)) 
    d0=arb(dot(A,e1))/arb(ga*gb).sqrt()
    print('test',a,b,'f',d0.str(9),'square',float(z1),float(z2),flush=True)
    errors=[]
    for i,(v,e,w,z,f0) in enumerate([(A,e1,gb,z1,pairs[0][0]*Bimage),(B,e2,ga,z2,(V*aa)*Q(1,512)-center[1]*e2)]):
        J,K=pairs[i]
        h=dot(v,G*v)
        m=dot(v,e)/h
        y=K+dec('.00010')**2*G
        rhs=f0-m*J*v
        u=y.solve(rhs)
        C=dot(u,G*u)/w
        err=z-dot(v,e)**2/(w*h)+(dot(u,K*u)-2*dot(u,rhs))/w
        check(err>=0)
        print('residual, preimage',i,arb(err).sqrt().str(9),arb(C).sqrt().str(9),flush=True)
        errors.append((arb(err).sqrt(),arb(C).sqrt()))
    return d0,errors
def certificate(a,b):
    d0,errors=evaluate(a,b)
    c=a+b+1
    eta=arb('.81')
    # integral (Re g')^2 or (Im g')^2 = pi*(b+1)^2 C(2b+2,b+1)/2^(2b+3)
    cost=eta**2*(b+1)**2*comb(2*b+2,b+1)/(48*(1-eta)*2**(2*b+3))
    D=arb(fac(c))/fac(a)*2**(b+1)*(arb(fac(2*a))/fac(2*c)).sqrt()
    norm=2/eta*D*((1+cost/a)*(1+cost/c)).sqrt()
    A=arb('5.32729');B=A*(1+arb(5).sqrt())/2
    T=arb('9.11')
    ea=((arb('5.33658')**2-A**2+T**2*arb('.000043')**2)/(T**2-A**2)).sqrt()
    eb=((arb('8.63701')**2-B**2+T**2*arb('1.04e-11'))/(T**2-B**2)).sqrt()
    # order: (H projection, charge RMS, error in static charge normalized)
    eps=[ea,eb]
    lin=sum(r*eps[i]+t*(s+q) for i,((r,t),s,q) in enumerate(zip(errors,
         map(arb,['.00003123','.000002378']),map(arb,['.0000016','.0000033']))))
    quad=norm*ea*eb
    lo=(1-ea**2).sqrt()*(1-eb**2).sqrt()*d0-lin-quad
    hi=d0+lin+quad
    print('A B deviations',ea.str(7),eb.str(7),'cost',cost.str(7),'operator',norm.str(7),flush=True)
    print('linear,quadratic',lin.str(7),quad.str(7),'interval',lo.str(10),hi.str(10),flush=True)
    if a==24:check(lo>arb('.620'))
    if a==5:check(hi<arb('.298'))
if __name__=='__main__':
    checkmass()
    for a,b in [(24,18),(5,35)]:certificate(a,b)



