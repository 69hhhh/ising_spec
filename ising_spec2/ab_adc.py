"""A lower estimate for the third AD residue using a moment and the AB anchors."""
from ab_interpolate import *
from flint import acb
from math import factorial as fac
def avg(N=4096):
    ctx.prec=768
    P,E=polynomials()
    def around(row,c):
        q=row[:]
        for i in range(1,len(row)):
            for j in range(len(row)-i):q[j+1]+=q[j]*c
        return q
    charts=[]
    for j in range(64):
        x=B(2*j+1)/128
        charts.append((x,around(P,x)))
    ctx.prec=136
    Y=B(0)
    for i in range(N):
        t=B.pi()*B(i).union(B(i+1))/N
        x=(t/2).cos();v=x*x
        c0,D=charts[max(0,min(63,int(float(v.mid())*64)))]
        y=at(D,v-c0)
        h=B(675*81)/8*2*B.pi()*u/den*(1-28*v/(den*B("5.32729")**2))/(1-lam*v).sqrt()
        check(y>0)
        Y+=4*x/(B(".96")**2*y*h*N)
    print("integral upper",Y.sqrt().upper().str(12))
    return Y.sqrt().upper()
def get(a=26,b=23):
    p=[z(x*x) for x in (1,u,2*(B.pi()/30).cos(),2*u*(7*B.pi()/30).cos())]
    E=avg()
    scales=[B('.5358'),B('3.1193'),B('2.7895')]
    check(E<B('.0142'))
    limits=[('7.08113','7.08114'),('4.31862','4.31863'),('1.33711','1.33712'),('0','.01231')]
    for i in range(4):
        def fun(y,an):
            H=(1+y)*(1+u*y)
            x=y*y
            q=-(1-y)*(1-u*y)/H
            v=y**(2*a-1)*(1-x)**(b+2)*fac(a+b+1)/fac(a)/fac(b)
            v*=135*u.sqrt()/8/H/((1+u)*d(q,p[-1]))
            if i==3:return -v*E*B('1.04')*H/(2*(1+u))
            t=p[i]
            ds=4*den*(1-t)/(1+t)**3
            return -v*y*(1+t)*d(t,p[-1])/(t*ds*(q-t))*scales[i]
        t=acb.integral(fun,0,1,abs_tol=1e-13,rel_tol=1e-13)
        l,r=map(B,limits[i]);check(l<t.real<r)
        print(i,t.real.str(11),(t.real/B('5.33544')).str(11))



from two_bands import read,dec,G,hmax,arb,arb_mat,check,ww,ctx,Q
def verify(r):
    ctx.prec=768
    C,D,H=read()
    r=dec(r)
    K=D-2*r*C+r*r*G
    J=C-r*G
    check(ww[0]==() and G[0,0]==1)
    T=arb_mat([[1]]+[[0]]*(len(ww)-1))
    def p(u,M,v):return (u.transpose()*arb_mat(M)*v)[0,0]
    L=arb_mat(K+G/Q(10**13)).inv()
    v=L*arb_mat(G)*T
    v=v/p(v,G,v).sqrt()
    w=L*arb_mat(J)*T
    b=p(v,G,T)-p(v,J,w)
    y=T-v*b
    e=(p(y,G,y)+p(w,K,w)-2*p(y,J,w)).sqrt()
    d=p(v,K,v).sqrt()
    m=(p(v,H,v)*arb(hmax)).sqrt()
    wnorm=p(w,G,w).sqrt()
    print('coefficient, e, w, spread, mass upper',*[x.str(12) for x in [b,e,wnorm,d,m]])


    e0=(p(T,G,T)+p(w,K,w)-2*p(T,J,w)).sqrt()
    if r>0:
        check(e0+arb(".00000148")*wnorm<arb(".9717"))
    else:
        ratio=2*(arb.pi()*7/5).cos()/u**7
        c=(arb(".72478146")+arb(0,".00000148"))*ratio-arb(r)
        check(abs(c)<arb(".000000042"))
        check(b>arb(".19612") and e<arb(".000167") and d<arb(".000004") and m<arb("8.638"))
        check(wnorm<159 and (d/arb(".74"))**2<arb("1e-10"))
        q=(arb("9.36")**2*(1-arb("1e-10"))-m*m)/(arb("9.36")**2-(arb("5.32729")*u)**2)
        print("B overlap",q.sqrt().str(10),(b*q.sqrt()-e-wnorm*abs(c)).str(10))
        check(b*q.sqrt()-e-wnorm*abs(c)>arb(".19360"))
        check(e0+wnorm*abs(c)<arb(".19614"))
def moment():
    from null_forms import evaluate
    from math import comb
    v,((r,t),(s,w))=evaluate(26,23)
    a=B("5.32729")
    T=B("9.36")**2
    x=((B("5.33658")**2-a*a+B(".000043")**2*T)/(T-a*a)).sqrt()
    y=((B("8.63701")**2-(u*a)**2+B("1.04e-11")*T)/(T-(u*a)**2)).sqrt()
    check(x<B(".041") and y<B(".150"))
    C=B(comb(22,11))/(4**11*48)*(B(48)*(1+B(12)/21)+B(16)/7*24**2)
    D=B(5)/4*fac(50)/fac(26)*2**24*(B(fac(52))/fac(100)*(1+C/26)*(1+C/50)).sqrt()
    D+=B(5)/4*fac(50)/fac(26)*2**24*2*C*fac(75)/fac(100)
    check(C<B("4.90") and D<B("1.70"))
    err=r*x+s*y+t*B(".00003283")+w*B(".000005678")
    lo=v*((1-x*x)*(1-y*y)).sqrt()-err-D*x*y
    print("operator",C.str(8),D.str(8),"linear",err.str(8),"lower",lo.str(11))
    check(lo>B(".748"))
def reach():
    ctx.prec=180
    pi=B.pi()
    def s(i):return (pi*i/30).sin()
    def ref(j):
        b=prod((s(j)+s(k))/(s(j)-s(k)) for k in (2,10,12) if k!=j)
        if j in (2,12):b*=2*(pi*j/30).tan()
        return b
    E=B(".00000056")
    D=2*u*(pi*7/30).cos()
    base=(2*pi*8/(675*81)).sqrt()/pi
    ca=u.sqrt()*s(24)*base/B(".5358")
    cb=u.sqrt()*s(18)*u**2*base/B("3.1193")
    check(B(".348")*s(12)>E+(B(206)/148).log())
    d=B("5.32729")
    # Include all possible scale parameters of the inner factor.
    out=[]
    for i in range(3480):
        l=B(i).union(B(i+1))/10000
        R2,S6,R12,S14=[ref(k)*(-l*s(k)+B(0,E)).exp() for k in (2,6,12,14)]
        N=(R2*S14).sqrt()
        H=(R12*S6).sqrt()
        # N here is sqrt of the inner product. The norm differs by < 1.1e-6 relatively.
        x=B(".9717")*ca*R12.sqrt()
        y=B(".19360")*cb*H
        ell=(B(".748")-B(".01231")/d-B("7.08114")*x+B("4.31862")*y)/B("1.33712")
        check(ell>0)
        Y=D.sqrt()*s(5)*base*u**2*B(".19614")*B("5.33617")*N/B(".67118")
        X=(D/u).sqrt()*s(9)/s(14)*H/(N*B("1.0000011"))*B("2.7895")*d*ell/B("8.2406")
        out.append([Y.upper(),X.lower(),(X-B(".25")*(Y-1)).lower(),ell.lower()])
    y,x,k,h0=map(list,zip(*out))
    check(max(y)<B("1.001") and min(x)>B(".860") and min(k)>B(".865") and min(h0)>B(".1625"))
    print("upper R_B, lower -R_C, combined, -R_AB/C per mass",
          *[v.str(11) for v in (max(y),min(x),min(k),min(h0))])
if __name__=='__main__':
    get()
    for v in (".72478146","-.01542786"):verify(v)
    moment()
    reach()


