"""Eight. Integer quadratic weights and interval verification of the magnetic pole.
Run from ising_spec2 using the same flint library as ad7_hardy.
"""
from ad5_hardy import (M,B,ctx,n,N,words,check,grams,covariance,mul,comb,prod,json,Path,charts,dist)
from flint import acb,arb_poly,arb_series as series
low=B("5.32729")
high=B("5.33617")
s=lambda j:(B.pi()*j/30).sin()
def mass(i,j=1):
    b=2*(j*B.pi()/5).cos()
    c=2*(j*B.pi()/30).cos()
    return {1:B(1),2:b,3:c,5:1+2*(j*B.pi()/15).cos(),6:b*c}[i]
poles={11:[20,12,2],12:[24,18,14,8],13:[29,21,19,13,11,3],15:[28,22,20,18,14,12,10,4],
       26:[29,25,23,21,19,19,17,15,13,13,11,9,7]}
use={11:[20,12,2,-1,8],12:[24,18,14,8,4,2,10,0],13:[29,21,19,13,11,7,3],
     15:[28,22,20,18,4],26:[29,25,23,21,19,13]}
blocks={11:[2,10,12],12:[6,8,12,14],13:[1,3,9,11,11,13],15:[2,4,8,10,10,12,12,14],
        26:[1,3,5,7,7,9,9,11,11,11,13,13,13,15]}
def info(ij,h):
    i,j=divmod(ij,10)
    a,b=mass(i),mass(j)
    T=(a+b)**2;T1=T+2*a*b*(B(h).cosh()-1)
    return i,j,a,b,T,T1
def val(ij,k):
    i,j=divmod(ij,10)
    return mass(i)**2+mass(j)**2+2*mass(i)*mass(j)*(k*B.pi()/30).cos() if k>=0 else B(0)
def zend(y,t):
    v=(1-y/t).sqrt()
    return (1-v)/(1+v)
def average(d,a,b,T):
    U,V=[B(1),(a*a-b*b)/T],[B(0),a*a/T]
    L=[[B(1)],[x/2 for x in U]]
    for k in range(2,2*d+1):
        w=mul(U,L[-1])
        for j,v in enumerate(mul(V,L[-2])):w[j]-=v
        L.append(w)
    return M([row+[0]*(2*d+1-len(row)) for row in L])
def matrix(ij,rows,H,G7,cov):
    i,j,a,b,T,T1=info(ij,3)
    weights=[M(r)/B(10)**82 for r in rows]
    Q=[z.transpose()*z for z in weights]
    norm=sum(q[t,h]*g[t,h] for q,g,d in zip(Q,[H,G7],[n,N]) for t in range(d) for h in range(d))
    print('budget',norm.str(13),flush=True)
    check(B('.999')<norm<B('1.001'))
    h=45
    mat=[]
    for w in words:
        p=[B(1)]
        for k in w:
            r=mass(j,k)/b**k
            z=[r*comb(k,t)*(-1)**t for t in range(k+1)]
            z[k]+=mass(i,k)/a**k
            p=mul(p,z)
        check(len(p)<=h+1)
        mat.append(p+[0]*(h+1-len(p)))
    ans=[]
    for d,q in zip([n,N],Q):
        check(q.ncols()==d)
        P=M(mat[:d])
        for x in cov:
            J=M([[q[t,k]*x[t,k]/norm for k in range(d)] for t in range(d)])
            R=P.transpose()*J*P
            ans.append([sum(R[k,t-k] for k in range(h+1) if 0<=t-k<=h) for t in range(2*h+1)])
    Y=M(ans)*average(h,a,b,T)
    A=[arb_poly(row) for row in Y.tolist()]
    w=arb_poly([B(1),-28/(low**2*T)])
    k=arb_poly([B(0),1/(high**2*T)])
    p=A[0]*w+A[2]*k
    e=A[1]*w+A[3]*k
    tab=charts([list(reversed(z.coeffs())) for z in [p,e]],128)
    return [(x,arb_poly(p1[::-1]),arb_poly(e1[::-1])) for x,(p1,e1) in tab]
def outer(ij,h,tab,hs,m=1024):
    ctx.prec=240
    ctx.cap=17
    i,j,a,b,T,T1=info(ij,h)
    rho=T/T1
    ps=[zend(val(ij,g),T1) for g in hs]
    fac=B(675*81)/8*B.pi()*(1 if i==j else 2)*a*b/T1
    l=(a-b)**2/T1
    J=[B(0)]*len(ps)
    dt=B.pi()/(2*m)
    maxerr=B(0)
    X=[dt**k/(k+1) for k in range(0,17,2)]
    for it in range(m):
        v0=dt*(2*it+1)
        y0=(1+v0.cos())/2
        c0,p,e=tab[max(0,min(len(tab)-1,int(float((rho*y0).mid())*len(tab))))]
        cs=p.coeffs()[::-1]
        for diff in [False,True]:
            c=series([v0+(B(0,dt.upper()) if diff else 0),1]).cos()
            v=(1+c)/2
            x=rho*v-c0
            yy=series([0])
            for u in cs:yy=yy*x+u
            if diff:
                check(yy[0]>0)
                bound=(e(x[0]).upper()/yy[0].lower()).sqrt().upper()
                check(bound.is_finite())
                maxerr=max(maxerr,bound)
            f=(yy*fac/((1-l*v)*(1-rho*v)).sqrt()).log()
            for k,q in enumerate(ps):
                g=f*(1-q*q)/(1+q*q-2*q*c)
                if diff:J[k]+=B(0,abs(g[16]*X[8]).upper())/m
                else:J[k]+=sum(g[2*z]*X[z] for z in range(8))/m
    print(ij,h,'relative error',maxerr.str(10),'maxrad',max(x.rad() for x in J).str(5),flush=True)
    check(maxerr<B('.1'))
    return [low*(1-maxerr)*((1-p*p)/4).sqrt()*(x/2).exp() for x,p in zip(J,ps)]
orders=(1,5,7,9,11,13,15)
def phase(ij,h,k0):
    ctx.prec=196
    i,j,c,b,T,T1=info(ij,h)
    y=val(ij,k0)
    d=(T1-T).sqrt()
    a=(T1-y).sqrt()
    H=d/(2*(b*c).sqrt())
    K=[s(t) for t in blocks[ij]]
    def integral(k):
        B0=mass(i,k)*mass(j,k) if k else None
        if k==15:B0={11:1,12:2,13:2,15:3,26:8}[ij]
        def func(t,analytic):
            v=t.sin()
            x=H*v
            sh=2*x*(1+x*x).sqrt(analytic=analytic)
            def atan(v):
                return ((1+1j*v).log(analytic=analytic)-(1-1j*v).log(analytic=analytic))/(2j)
            if k0==0:
                assert ij==12
                sh1=2*H*(1+x*x).sqrt(analytic=analytic)
                if k:
                    h1=1+2*x*x
                    u0,u1=0,1
                    for _ in range(k-1):
                        u0,u1=u1,2*h1*u1-u0
                    return -B0*sh1*u1/B.pi()
                def sinc(z):
                    if z.abs_upper()<B('.25'):
                        ss=0
                        for i0 in reversed(range(50)):ss=B(1)/(2*i0+1)-ss*z*z
                        err=B(0,B(2)**-198)
                        return ss+acb(err,err)
                    return atan(z)/z
                return (2/B.pi())*sum(sh1/q*sinc(sh/q) for q in K)
            if k==0:val=B.pi()*(ij==11)/2+sum(atan(sh/q) for q in K)
            elif k==1:val=-b*c*sh/2
            else:
                a1=1+2*x*x
                val=-B0*((a1+sh)**k-(a1-sh)**k)/4
            return 2*a*d*v/(T-y+d*d*v*v)/B.pi()*val
        lo=B(0)
        q=acb.integral(func,lo,B.pi()/2,abs_tol=1e-29,rel_tol=1e-29,eval_limit=40000)
        check(q.imag.contains(0) and q.real.rad()<B('1e-20')*(1+abs(q.real)))
        return q.real
    return [integral(k) for k in (0,*orders)]
def setup():
    ctx.prec=832
    H,G7=grams()
    cov=covariance(G7)
    data=json.loads(Path("data/bg8_rows.json").read_text())
    out={}
    for key,rows in data.items():
        ij,h=key.split('_');ij=int(ij)
        hs=use[ij] if h in ('4.3','3.0') else use[ij][:5]
        ctx.prec=832
        tab=matrix(ij,rows,H,G7,cov)
        F=outer(ij,h,tab,hs)
        out[key]=[[f,*phase(ij,h,l)] for f,l in zip(F,hs)]
    return out


class Factor:
    # constant times exp(sum_j v[j] log I(i j gamma))
    def __init__(self,a,v=None):
        self.a=B(a)
        self.v=v or {}
    def __mul__(self,t):
        if not isinstance(t,Factor):t=Factor(t)
        v=self.v.copy()
        for j,a in t.v.items():v[j]=v.get(j,0)+a
        return Factor(self.a*t.a,v)
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __truediv__(self,t):
        return self*Factor(1/t.a,{j:-a for j,a in t.v.items()})
    def sqrt(self):
        check(self.a>0)
        return Factor(self.a.sqrt(),{j:a/2 for j,a in self.v.items()})
def getc():
    def S(j):
        w=prod((s(j)+s(h))/(s(j)-s(h)) for h in [2,10,12] if j not in (h,30-h))
        if j in (2,12,20):w*=2*(j*B.pi()/30).tan()
        return Factor(w,{j:B(1)})
    k,g,m=[S(j).sqrt() for j in (2,20,12)]
    H=m*S(6).sqrt(); P=k*S(14).sqrt(); X=S(8)*g*k/m
    L=k*S(4).sqrt();N=k*k*S(14).sqrt()/g
    t=S(8)*g*g/m;z=-L*X*S(8)/S(4)/m
    A=(2*B.pi()/(B(675*81)/8)).sqrt()/(2*B.pi());b=mass(2)**2*A
    return {
      11:{20:(1,-g*A),12:(2,m*b),2:(3,-k),-1:(0,-B(8)/135),8:(5,1)},
      12:{24:(1,m*A),18:(2,-H*b),14:(3,X),8:(4,-P),4:(6,1),2:(7,1),10:(11,1),0:(12,1)},
      13:{29:(1,-k*A),21:(2,g*m/k*b),19:(5,g*k),13:(4,m*P/k),11:(6,-m*k),7:(8,1),3:(10,-L)},
      15:{28:(3,-L),22:(4,g*m*P/k/L),20:(7,-g*m*L/k),18:(8,g*L),4:(9,1)},
      26:{29:(2,-N*b),25:(3,H/N*X),23:(11,H*N),21:(12,t/N*H*m),19:(10,-N*t*z),13:(9,N*X*z/k)}}
def geometry(data,h):
    ctx.prec=440
    full=h=='4.3'
    R=[23,9,7,6,55] if full else [25,39,36]
    check(sum(R)==100)
    size=31 if full else 15
    cols=13 if full else 7
    L=M(size,size)
    rows=[]
    for (ij,d),weight in zip(getc().items(),R):
        hh=h if ij!=26 else '3.0'
        i,j,a,b,T,T1=info(ij,hh)
        hs=use[ij] if full else use[ij][:5]
        tab=data[str(ij)+'_'+hh]
        assert len(hs)==len(tab)
        def point(t):return zend(val(ij,t),T1)
        ps=list(map(point,hs))
        start=len(rows)
        for l,(t,(f,base,*phase0)) in enumerate(zip(hs,tab)):
            col,v=d[t]
            if not isinstance(v,Factor):v=Factor(v)
            assert len(phase0)==len(orders)
            p=ps[l]
            c=(B(weight)/(100*a*b)).sqrt()*f*base.exp()*v.a
            if i!=j:c/=p
            for t0 in poles[ij]:
                if t0==t:c*=-2*a*b*s(t)/((1-p*p)*4*T1*(1-p)/(1+p)**3)
                else:
                    q=point(t0)
                    c*=(p-q)/(1-p*q)
            for u,q in enumerate(ps[:l+1]):
                e=(1-q*q).sqrt()/(1-p*q)
                for z in ps[:u]:e*=(p-z)/(1-p*z)
                L[start+l,start+u]=e
            slope=[val0-sum(y*s(k*jj) for jj,y in v.v.items()) for k,val0 in zip(orders[:-1],phase0[:-1])]
            tail=(abs(phase0[-1]),sum(abs(y) for y in v.v.values()),B(hh).exp())
            rows.append((col,c,slope,tail))
    check(len(rows)==size)
    return L.inv(),rows,cols
def I0(n):
    return M([[int(i==j) for j in range(n)] for i in range(n)])
def test(geo,low0,hi):
    L,rows,n=geo
    mid=(low0+hi)/2
    r=hi/(8*s(10))
    D=M(len(rows),n)
    errs=[]
    for i,(j,c,sl,(t,y,e)) in enumerate(rows):
        D[i,j]=c*(sl[0]*mid).exp()
        z=(r*e)**2
        check(z<1)
        errs.append(hi*r**14*(t*(1+z)/(1-z)**2+y/(1-r*r)))
    A=(L*D).mid()
    W=((A.transpose()*A).inv()*A.transpose()).mid()
    S=I0(n)
    for k in range(3):
        T=S*W
        u=T*T.transpose()
        for j in range(k+1,n):
            for i in range(k+1):S[j,i]=(S[j,i]-S[k,i]*u[j,k]/u[k,k]).mid()
    U=S*W
    Z=U*L
    Y=D*S.inv()
    C=Z*Y
    widths=[(hi-low0)/2]+[hi*r**(k-1) for k in orders[1:-1]]
    def change(v):
        return Z*M([[x*t for x in row] for row,t in zip(Y.tolist(),v)])
    v=[[x*y for x,y in zip(sl,widths)] for _,_,sl,_ in rows]
    unit=B(0,1)
    for w in zip(*v):
        C+=change(w)*unit

    rem=[]
    for row,t in zip(v,errs):
        e=sum(abs(x) for x in row)+t
        rem.append(B(0,(t+e*e*e.exp()/2).upper()))
    C+=change(rem)

    try:
        J=C.inv()
        row=M([J.tolist()[0]])*U
        return sum(abs(x)**2 for x in row.tolist()[0]).sqrt().upper()
    except (ValueError,ZeroDivisionError):
        return B(1000)
def verify():
    data=setup()
    ctx.prec=440
    for h,b,e,limit in [('4.3',0,1400,'.780'),('3.8',1400,2200,'.776'),('3.5',2200,4000,'.822')]:
        geo=geometry(data,h)
        bounds=[test(geo,B(x)/100000,B(x+4)/100000) for x in range(b,e,4)]
        largest=max(bounds)
        print('h',h,'lambda x100000',b,e,'cells',len(bounds),'max',largest.str(12),flush=True)
        check(all(x.is_finite() and x<B(limit) for x in bounds))
    print('OK. The assumed absence of the eighth magnetic pole contradicts the norm bounds.')
if __name__=='__main__':verify()



