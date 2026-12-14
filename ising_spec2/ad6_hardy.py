"""Four disk bounds. All proof comparisons use Arb endpoints or exact rationals."""
from ad5_hardy import (M,B,ctx,u,C,D,N,n,words,check,grams,covariance,mul,at,
                       comb,prod,json,Path,charts,dist)
import ad5_hardy as a5
from flint import arb_poly
low=B("5.32729")
high=B("5.33617")
s=lambda j:(B.pi()*j/30).sin()
F=2*u*(4*B.pi()/30).cos()
def matrix(j,rows,H,G7,cov):
    b=[B(1),u,D][j]
    def factor(k):
        if j==0:return B(1)
        a=2*(B.pi()*k/5).cos()
        if j==2:a*=2*(B.pi()*7*k/30).cos()
        return a/b**k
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
def evaluate(j,b,T,tab,d0,m=8192):
    ctx.prec=160
    def z(s):
        v=(1-s/T).sqrt()
        return (1-v)/(1+v)
    poles=[[B(1),u,C],[B(1),u,C,D],[u,C,D,(1+D**2).sqrt(),F,u*C]][j]
    P=[z(k*k) for k in poles]
    ps=[P[0],P[1],P[2],[B(0),P[-1],P[-1]][j]]
    d=[B(i)/10**8 for i in d0]
    fac=B(675*81)/8*B.pi()*(1 if j==0 else 2)*b/T
    l=(1-b)**2/T
    L=[B(0)]*4
    maxerr=B(0)
    dt=B.pi()/m
    for i in range(m):
        c=(dt*(2*i+1)/2).cos()
        v=(1+c)/2
        c1=(dt*B(i).union(B(i+1))).cos()
        x=(1+c1)/2
        h,p,g,gg,e=tab[max(0,min(len(tab)-1,int(float(v.mid())*len(tab))))]
        y=p(x-h)
        if not y>0:raise ArithmeticError((j,i,'nominal',y))
        err=e(x-h)
        maxerr=max(maxerr,(err.upper()/y.lower()).sqrt().upper())
        f=(p(v-h)*fac/(1-l*v).sqrt()).log()
        f0=(y*fac/(1-l*x).sqrt()).log()
        ratio=g(x-h)/y
        f1=ratio+l/2/(1-l*x)
        f2=gg(x-h)/y-ratio*ratio+l*l/2/(1-l*x)**2
        for k,q in enumerate(ps):
            den=1+q*q-2*q*c1
            r=4*q/den
            deriv=(1-q*q)/den*((f2+2*r*(f1+r*f0))*x*(1-x)-(f1+r*f0)*c1/2)
            L[k]+=((1-q*q)/(1+q*q-2*q*c)*f+B(0,abs(deriv).upper())*dt**2/24)/m
    def norm(d):return sum(q*r/(1-x*y) for x,q in zip(ps,d) for y,r in zip(ps,d)).sqrt()
    rhs=norm(d)
    if j==2:
        z0=z((1-b)**2)
        rhs+=B('.001')*norm([t*dist(x,z0).sqrt() for t,x in zip(d,ps)])
    print('relative error',maxerr.str(9),'kernel norm',rhs.str(9),flush=True)
    check(maxerr<B('.1'))
    co=[]
    for i,(x,h,t) in enumerate(zip(ps,L,d)):
        val=((1+x)/2).sqrt()*(h/2).exp()*t
        if j==0 and i==3:val*=prod(-p for p in P)
        elif j==2 and i==3:val=B(0)
        else:
            val*=prod(dist(x,p) for k,p in enumerate(P) if k!=i)
            val/=4*T*(1-x)/(1+x)**3*(1-x*x)*(x if j else 1)
        co.append(val*low*(1-maxerr)/rhs)
    print("coefficients",*[v.str(13) for v in co],flush=True)
    return co
def disks():
    ctx.prec=832
    H,G7=grams()
    cov=covariance(G7)
    ans=[]
    data=json.loads(Path('data/ad6_rows.json').read_text())
    for j,c in zip([0,1,1,2],data):
        ctx.prec=832
        ans.append(evaluate(j,*matrix(j,c['rows'],H,G7,cov),c['d']))
    return ans


def eliminate(co,nstep=3480):
    ctx.prec=144
    def ref(j):
        t=prod((s(j)+s(k))/(s(j)-s(k)) for k in (2,10,12) if k!=j and k!=30-j)
        return t*2*(B.pi()*j/30).tan() if j in (2,12,20) else t
    jobs=(2,6,8,12,14,20)
    base=[(s(j),ref(j)) for j in jobs]
    k0=(2*B.pi()*8/(675*81)).sqrt()/B.pi()
    AA,AB,AB1,AD=co
    neg=[B('100')]*2
    for i in range(nstep):
        l=B('.348')*B(i).union(B(i+1))/nstep
        r2,t6,t8,r12,t14,r20=[f*(-l*a+B(0,'.00000056')).exp() for a,f in base]
        h=(r12*t6).sqrt()
        g=r20.sqrt();m=r12.sqrt()
        p=(r2*t14).sqrt()
        v=p*B(1).union(B('1.0000011'))
        aa=[AA[0]*k0*s(20)*g,-AA[1]*k0*s(12)*m*u*u,AA[2]*s(2)*m/(u.sqrt()*s(14)*t8*g),B(0),-AA[3]*8/135]
        def ab(q):return [-q[0]*k0*u.sqrt()*s(24)*m,q[1]*k0*u.sqrt()*s(18)*u*u*h,-q[2],q[3],B(0)]
        ab0=ab(AB);ab1=ab(AB1)
        ad=[B(0),AD[0]*k0*D.sqrt()*s(5)*u*u*p*p/v,-AD[1]*(D/u).sqrt()*s(9)/s(14)*h/v,AD[2]*(D/u).sqrt()*s(17)/s(8)*t8*g/v,B(0)]
        j=int(i*348>=72*nstep)
        a,b,c=[ab0,ab1,ad] if not j else [aa,ab1,ad]
        det=b[2]*c[3]-c[2]*b[3]
        w=(a[3]*c[2]-a[2]*c[3])/det
        t=(a[2]*b[3]-a[3]*b[2])/det
        check(w>0 and t>0)
        u1,u2,u0=[(a[k]+w*b[k]+t*c[k])/(1+w+t) for k in (0,1,4)]
        check(u1<0 and u2>0)
        lo=u1*B('.9717')+u2*B('.19360')+u0
        if i in (0,nstep-1,int(nstep*72/348),int(nstep*72/348)-1):
            print('cell',i,'w,t',w.str(8),t.str(8),'lower',lo.str(10))
        neg[j]=min(neg[j],lo.lower())
    print("Lower bounds",*[f.str(12) for f in neg])
    check(min(neg)>1)
if __name__=='__main__':eliminate(disks())


