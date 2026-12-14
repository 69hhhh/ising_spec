"""Seven: phase integrals and four positive weights. All proof comparisons use Arb endpoints or exact rationals."""
from ad5_hardy import (M,B,ctx,u,C,D,N,n,words,check,grams,covariance,mul,at,
                       comb,prod,json,Path,charts,dist)
import ad5_hardy as a5
from flint import arb_poly
low=B("5.32729")
high=B("5.33617")
s=lambda j:(B.pi()*j/30).sin()
F=2*u*(4*B.pi()/30).cos()
def matrix(j,rows,H,G7,cov):
    b=mass(j)
    def factor(k):
        return auto(j,k)/b**k
    weights=[M(r)/B(10)**82 for r in rows]
    Q=[z.transpose()*z for z in weights]
    val=sum(q[i,h]*g[i,h] for q,g,d in zip(Q,[H,G7],[n,N]) for i in range(d) for h in range(d))
    print('budget',val.str(13),flush=True)
    check(B('.999')<val<B('1.001'))
    h=45
    mat=[]
    for w in words:
        p=[B(1)]
        for k in w:
            r=factor(k)
            z=[r*comb(k,i)*(-1)**i for i in range(k+1)]
            z[k]+=1
            p=mul(p,z)
        mat.append(p+[0]*(h+1-len(p)))
    ans=[]
    for d,q in zip([n,N],Q):
        check(q.ncols()==d)
        P=M(mat[:d])
        for x in cov:
            J=M([[q[i,k]*x[i,k]/val for k in range(d)] for i in range(d)])
            R=P.transpose()*J*P
            ans.append([sum(R[k,i-k] for k in range(h+1) if 0<=i-k<=h) for i in range(2*h+1)])
    T=(1+b)**2
    a5.D=b;a5.T=T
    Y=M(ans)*a5.average(h)
    A=[arb_poly(row) for row in Y.tolist()]
    w=arb_poly([B(1),-28/(low**2*T)])
    k=arb_poly([B(0),1/(high**2*T)])
    p=A[0]*w+A[2]*k
    e=A[1]*w+A[3]*k
    tab=charts([list(reversed(z.coeffs())) for z in [p,e]],128)
    out=[]
    for x,(p1,e1) in tab:
        t=arb_poly(p1[::-1]);d=t.derivative()
        out.append((x,t,d,d.derivative(),arb_poly(e1[::-1])))
    return b,T,out

from flint import acb,arb_series as series
from functools import lru_cache
def auto(j,k):
    return {1:B(1),2:2*(k*B.pi()/5).cos(),3:2*(k*B.pi()/30).cos(),5:1+2*(k*B.pi()/15).cos()}[j]
def mass(j):return auto(j,1)
species=[1,2,3,5]
blocks={1:[2,10,12],2:[6,8,12,14],3:[1,3,9,11,11,13],5:[2,4,8,10,10,12,12,14]}
poles={1:[20,12,2],2:[24,18,14,8],3:[29,21,19,13,11,3],5:[28,22,20,18,14,12,10]}
use={1:[20,12,2,0,8],2:[24,18,14,8,4,2],3:[29,21,19,13,11,7],5:[28,22,20,18]}
def val(j,i):
    b=mass(j)
    return 1+b*b+2*b*(i*B.pi()/30).cos() if i else B(0)
def zend(y,t):
    v=(1-y/t).sqrt()
    return (1-v)/(1+v)
def phase(j,b,T,T1,y):
    d=(T1-T).sqrt()
    a=(T1-y).sqrt()
    H=d/(2*b.sqrt())
    K=[s(t) for t in blocks[j]]
    def integral(k):
        B0=auto(j,k) if k else None
        def func(t,analytic):
            v=t.sin()
            c=t.cos()
            x=H*v
            sh=2*x*(1+x*x).sqrt(analytic=analytic)
            def atan(v):
                l=acb(1)+1j*v
                m=acb(1)-1j*v
                return (l.log(analytic=analytic)-m.log(analytic=analytic))/(2j)
            if k==0:val=B.pi()*(j==1)/2+sum(atan(sh/q) for q in K)
            elif k==1:val=-b*sh/2
            elif k<9:
                a1=1+2*x*x
                val=-B0*((a1+sh)**k-(a1-sh)**k)/4
            else:val={1:1,2:2,3:2,5:3}[j]*(1+2*x*x+sh)**9/4
            return 2*a*d*v/(a*a-d*d*c*c)/B.pi()*val
        q=acb.integral(func,0,B.pi()/2,abs_tol=1e-25,rel_tol=1e-25)
        check(q.imag.contains(0) and q.real.rad()<B('1e-18')*(1+abs(q.real)))
        return q.real
    return [integral(i) for i in [0,1,5,7,9]]
def outside(j,h0,b,T,tab,m=1024):
    ctx.prec=180
    ctx.cap=13
    T1=T+2*b*(h0.cosh()-1)
    rho=T/T1
    ps=[zend(val(j,i),T1) for i in use[j]]
    fac=B(675*81)/8*B.pi()*(1 if j==1 else 2)*b/T1
    l=(1-b)**2/T1
    J=[B(0)]*len(ps)
    dt=B.pi()/(2*m)
    maxerr=B(0)
    X=[dt**k/(k+1) for k in range(0,13,2)]
    for i in range(m):
        v0=dt*(2*i+1)
        y0=(1+v0.cos())/2
        h,p,_,_,e=tab[max(0,min(len(tab)-1,int(float((rho*y0).mid())*len(tab))))]
        cs=p.coeffs()[::-1]
        for diff in [False,True]:
            c=series([v0+(B(0,dt.upper()) if diff else 0),1]).cos()
            v=(1+c)/2
            x=rho*v-h
            yy=series([0])
            for a in cs:yy=yy*x+a
            if diff:
                check(yy[0]>0)
                maxerr=max(maxerr,(e(x[0]).upper()/yy[0].lower()).sqrt().upper())
            f=(yy*fac/((1-l*v)*(1-rho*v)).sqrt()).log()
            for k,q in enumerate(ps):
                g=f*(1-q*q)/(1+q*q-2*q*c)
                if diff:J[k]+=B(0,abs(g[12]*X[6]).upper())/m
                else:J[k]+=sum(g[2*k]*X[k] for k in range(6))/m
    check(maxerr<B('.04'))
    print(j,'relative error',maxerr.str(10),'maxrad',max(x.rad() for x in J),flush=True)
    out=[]
    for x,v,i in zip(J,ps,use[j]):
        y=val(j,i)
        t,g,d5,d7,d9=phase(j,b,T,T1,y)
        c=low*(1-maxerr)*((1-v*v)/4).sqrt()*(x/2+t).exp()
        check(c>0)
        out.append([c,g,d5,d7,d9])
    return out
def setup(h='2.6',m=1024):
    ctx.prec=832
    H,G7=grams()
    cov=covariance(G7)
    data=json.loads(Path('data/ad7_rows.json').read_text())
    out={}
    for j in species:
        ctx.prec=832
        out[str(j)]=outside(j,B(h),*matrix(j,data[str(j)],H,G7,cov),m=m)
    return out
var=[1,2,3,0,5,1,2,3,4,6,7,1,2,5,4,6,8,3,4,7,8]
def cfg(h,c):
    ctx.prec=210
    rows=[];start=0
    R=M(21,21)
    for j,a in zip(species,[1,15,52,32]):
        b=mass(j);T=(1+b)**2
        T1=T+2*b*(h.cosh()-1)
        pol={i:zend(val(j,i),T1) for i in poles[j]}
        ps=[zend(val(j,i),T1) for i in use[j]]
        for k,(i,q,r0) in enumerate(zip(use[j],ps,c[str(j)])):
            f,g,e,u1,v=r0
            f*=prod(dist(q,p) for m,p in pol.items() if m!=i)
            if i in pol:f/=4*T1*(1-q)/(1+q)**3*(1-q*q)
            if j!=1:f/=q
            rows.append((f*B(a).sqrt()/10,g,e,u1,v))
            for z,x in enumerate(ps[:k+1]):
                R[start+k,start+z]=(1-x*x).sqrt()/(1-x*q)*prod(dist(q,y) for y in ps[:z])
        start+=len(ps)
    return R,rows
def ref(j):
    t=prod((s(j)+s(k))/(s(j)-s(k)) for k in [2,10,12] if k!=j and k!=30-j)
    return t*2*(B.pi()*j/30).tan() if j in (2,12,20) else t
def weight(l,err,base):
    r2,t4,t6,t8,r12,r20=[d*(-l*a+err).exp() for d,a in base]
    G,m,k,N,H=r20.sqrt(),r12.sqrt(),r2.sqrt(),(r2*t4).sqrt(),(r12*t6).sqrt()
    K=(2*B.pi()*8/(675*81)).sqrt()/B.pi()
    b,c,f=u,C,F
    A=[K*s(20)*G,-K*s(12)*m*b*b,s(2)*m/(b.sqrt()*s(14)*t8*G),-B(8)/135,B(1)]
    J=[-K*b.sqrt()*s(24)*m,K*b.sqrt()*s(18)*b*b*H,-B(1),B(1),B(1),B(1)]
    Q=[K*c.sqrt()*s(29)*k,G/k*c.sqrt()*s(21)/s(12)*A[1],-2*c.sqrt()*s(19)*G*k,-m/k*(c/b).sqrt()*s(13)/s(8),2*(c*b).sqrt()*s(11)*m*k,B(1)]
    U=[(f*t4).sqrt()*A[2],G/N*(f/c).sqrt()*s(22)/s(13)*Q[3],2*(f*b).sqrt()*s(20)*G*m*t4.sqrt(),-2*(f*c).sqrt()*s(18)*G*N]
    return A+J+Q+U
def verify(h,c,groups=100,N0=80):
    L,rows=cfg(h,c)
    check(B('.04')*h.exp()<8*s(10))
    inv=L.inv()
    base=[(ref(j),s(j)) for j in (2,4,6,8,12,20)]
    def build(l,center):
        r=l/(8*s(10))
        err=B(0, (l*r**4/(1-r*r)).upper()) if not center else B(0)
        w=weight(l,err,base)
        result=M(21,9)
        for i,(f,g,d5,d7,d9) in enumerate(rows):
            eps=B(0,(l*r**4*(abs(d5)+r*r*abs(d7)+r**4*d9/(1-r*r*(2*h).exp()))).upper()) if not center else B(0)
            result[i,var[i]]=w[i]*f*(l*g+eps).exp()
        return result
    def tail(a):return M([r[2:] for r in a.tolist()])
    def block(a):return M([r[:2] for r in a.tolist()])
    best=[B(-1)]*4
    for g in range(groups):
        center=(B(g)+B('.5'))/(25*groups)
        A=(inv*tail(build(center,True))).mid()
        D0=((A.transpose()*A).inv()*A.transpose()).mid()
        W=D0*inv
        for i in range(g*N0,(g+1)*N0):
            l=B(i).union(B(i+1))/(25*groups*N0)
            E=W*build(l,False)
            J=tail(E).inv()
            z=M([J.tolist()[0]])
            R=z*D0
            w0,w1=(-z*block(E)).tolist()[0]
            RR=sum(abs(t).upper()**2 for t in R.tolist()[0]).sqrt()
            hi=-(z*(block(E)*M([[1],[B('.9717')]])))[0,0]+RR
            check(w1>0 and hi.is_finite() and hi<B('.19360'))
            if i in (0,groups*N0-1):print(i,w0.str(9),w1.str(9),RR.str(9),hi.str(9),flush=True)
            v=i*4//(groups*N0)
            best[v]=max(best[v],hi.upper())
    print([f.str(11) for f in best],flush=True)
    check(max(best)<B('.19360'))
if __name__=='__main__':
    verify(B('2.6'),setup(),200,128)
