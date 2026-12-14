"""Mixed AAB incidence and G side gap 3.9562. See bg_aab.tex."""
from ac_cone import jit,math,np,add,sub,mul,div,neg,sq,rt,square,cmul,cdiv,ONE,TWO,jj
B0=(1.61803398874989,1.61803398874990)
cb=2*np.cos(np.pi*jj/5)
cd=cb*2*np.cos(np.pi*jj*7/30)
D0=(2.40486717237205,2.40486717237208)

mz=4*np.cos(np.pi/5)*np.cos(np.pi/30)-np.exp(1j*np.array([3,7])*np.pi/30)
powers=cb*2*np.cos(np.pi*jj/30)
xp=(powers-np.exp(1j*np.outer(np.array([3,7]),jj)*np.pi/30))*np.exp(-1j*np.outer(np.angle(mz),jj))
fr=xp.real.copy()
fi=xp.imag.copy()
mf=np.abs(mz)
@jit
def check1(r,t0,p,mode):
    X=ONE
    Y=p
    idx=(mode//2)%2
    F=(mf[idx]-1.e-13,mf[idx]+1.e-13)
    r2=sq(r);H=rt(add(ONE,r2))
    s=t0;s2=sq(s);K=rt(sub(ONE,s2))
    BG=mul(F,B0)
    XY=mul(X,Y)
    hk=mul(H,K)
    M=sub(add(sq(B0),sq(F)),add(sq(X),sq(Y)))

    Q=div(add(mul(BG,hk),div(M,TWO)),XY)
    I=div(mul(BG,r),XY)
    D=sub(add(sq(Q),mul(sq(I),s2)),ONE)

    b=mul(I,s)
    b=max(0.,b[0]),b[1]
    inn=div(D,TWO)
    def f(x,z):
        h=rt(add(sq(x),sq(z)))
        if x[0]>=0:return rt(add(x,h))
        return div(z,rt(sub(h,x)))
    R=f((inn[0],inn[0]),(b[0],b[0]))[0],f((inn[1],inn[1]),(b[1],b[1]))[1]
    if R[0]<=0:return 2
    if R[0]<.00001 and s[0]<=.01 and K[0]<.4:return 2
    B=rt(add(ONE,sq(R)))
    k1=div(Q,B)
    i1=div(I,R)
    if i1[1]>10000:return 2
    if s[0]>0.01:
        v1=div(rt(sub(ONE,sq(k1))),s)
        i1=max(0.,i1[0],v1[0]),min(v1[1],i1[1])
    if mul(i1,s)[1]<.99:
        k2=rt(sub(ONE,mul(s2,sq(i1))))
        if k1[1]<0:k2=neg(k2)
        if k1[0]>0 or k1[1]<0:k1=max(k1[0],k2[0]),min(k1[1],k2[1])
    if k1[0]>k1[1] or i1[0]>i1[1]:raise ArithmeticError('trig intersection')
    U=add(B,R)
    T=add(H,r)
    if mode&16:T=div(ONE,T)
    t=(mul(K,T),neg(T) if mode&16 else T)
    if mode&1:U=div(ONE,U)
    V=mul(k1,U),mul(i1,neg(U) if mode&1 else U)
    Vx=mul(X,V[0]),mul(X,V[1])
    den=add(F,mul(B0,t[0])),mul(B0,t[1])
    if add(sq(den[0]),mul(s2,sq(den[1])))[0]<=.0001:return 2
    q=cdiv((add(Y,Vx[0]),Vx[1]),den,s2)
    a=cmul(q,t,s2)
    for P in (a,q,V):
        if max(-P[0][0],P[0][1],-P[1][0],P[1][1])>1000.:return 2
    a2=square(a,s2);q2=square(q,s2);v2=square(V,s2)
    fa=cmul(square(a2,s2),cmul(a2,a,s2),s2)
    fq=cmul(square(q2,s2),cmul(q2,q,s2),s2)
    fv=cmul(square(v2,s2),cmul(v2,V,s2),s2)
    j=7
    for l in range(7):
        while j<jj[l]:
            fa=cmul(fa,a2,s2);fq=cmul(fq,q2,s2);fv=cmul(fv,v2,s2);j+=2
        A=add(sub(mul(fa[1],(cb[l]-1.e-13,cb[l]+1.e-13)),fv[1]),mul(fq[1],(fr[idx,l]-1.e-12,fr[idx,l]+1.e-12)))
        W=mul(fq[0],(fi[idx,l]-1.e-12,fi[idx,l]+1.e-12))
        A=add(mul(A,s),neg(W) if mode&4 else W)
        if A[0]>0 or A[1]<0:return 0
    return 1
@jit
def go(x0,x1,y0,y1,z0,z1,mode,limit,lim):
    count=0;hits=np.zeros((300,6));nhit=0;lev=0
    stack=[(x0,x1,y0,y1,z0,z1,0)]
    while len(stack) and count<limit and nhit<300:
        a,b,c,d,e,f,h=stack.pop()
        count+=1;lev=max(lev,h)
        v=check1((a,b),(c,d),(e,f),mode)
        if v==0:continue
        if h>=lim:
            hits[nhit,0]=a;hits[nhit,1]=b;hits[nhit,2]=c;hits[nhit,3]=d;hits[nhit,4]=e;hits[nhit,5]=f
            nhit+=1;continue
        X=(b-a)/(1+a);Y=(d-c);Z=(f-e)*2
        if X>=Y and X>=Z:
            t=(a+b)*.5
            stack.append((a,t,c,d,e,f,h+1));stack.append((t,b,c,d,e,f,h+1))
        elif Y>=Z:
            t=(c+d)*.5
            stack.append((a,b,c,t,e,f,h+1));stack.append((a,b,t,d,e,f,h+1))
        else:
            t=(e+f)*.5
            stack.append((a,b,c,d,e,t,h+1));stack.append((a,b,c,d,t,f,h+1))
    return count,len(stack),lev,hits[:nhit]






F=(3.21834045852365,3.21834045852368)
B0=(1.61803398874989,1.61803398874990)
cc=2*np.cos(np.pi*jj/30)
cb=2*np.cos(np.pi*jj/5)
cd=cb*2*np.cos(np.pi*jj*7/30)
cf=cc*cb
D0=(2.40486717237205,2.40486717237208)
I2=(2.98899999999999,2.98900000000001)

@jit
def xy_test(r,t0,p,mode):
    m=(mode//2)%4
    X=ONE if m==0 else D0
    d=sq(p);Y=sub(sub(add(B0,F),X),d)
    if Y[1]<2.4184:return 0
    r2=sq(r);H=rt(add(ONE,r2))
    if mode&8:
        K=t0;s2=sub(ONE,sq(K));s=rt(s2)
    else:
        s=t0;s2=sq(s);K=rt(sub(ONE,s2))
    BG=mul(F,B0)
    if mul(add(TWO,mul(B0,K)),F)[1]<mul(sub((4.,4.),sq(B0)),H)[0]:return 0
    XY=mul(X,Y)
    hk=mul(H,K)
    if m!=1:M=sub(add(sq(B0),sq(F)),add(sq(X),sq(Y)))
    else:M=mul(d,add(F,Y))
    Q=div(add(mul(BG,hk),div(M,TWO)),XY)
    I=div(mul(BG,r),XY)
    if m!=1:D=sub(add(sq(Q),mul(sq(I),s2)),ONE)
    else:D=div(add(mul(sq(BG),sub(r2,s2)),mul(M,add(add(sq(B0),mul(BG,hk)),div(M,(4.,4.))))),sq(XY))
    b=mul(I,s)
    b=max(0.,b[0]),b[1]
    inn=div(D,TWO)
    def f(x,z):
        h=rt(add(sq(x),sq(z)))
        if x[0]>=0:return rt(add(x,h))
        return div(z,rt(sub(h,x)))
    R=f((inn[0],inn[0]),(b[0],b[0]))[0],f((inn[1],inn[1]),(b[1],b[1]))[1]
    if R[0]<=0:return 2
    if R[0]<.00001 and s[0]<=.01 and K[0]<.4:return 2
    B=rt(add(ONE,sq(R)))
    k1=div(Q,B)
    i1=div(I,R)
    if i1[1]>10000:return 2
    if s[0]>0.01:
        v1=div(rt(sub(ONE,sq(k1))),s)
        i1=max(0.,i1[0],v1[0]),min(v1[1],i1[1])
    if mul(i1,s)[1]<.99:
        k2=rt(sub(ONE,mul(s2,sq(i1))))
        if k1[1]<0:k2=neg(k2)
        if k1[0]>0 or k1[1]<0:k1=max(k1[0],k2[0]),min(k1[1],k2[1])
    if k1[0]>k1[1] or i1[0]>i1[1]:raise ArithmeticError('trig intersection')
    U=add(B,R)
    T=add(H,r)
    if mode&16:T=div(ONE,T)
    t=(mul(K,T),neg(T) if mode&16 else T)
    if mode&1:U=div(ONE,U)
    V=mul(k1,U),mul(i1,neg(U) if mode&1 else U)
    Vx=mul(X,V[0]),mul(X,V[1])
    den=add(F,mul(B0,t[0])),mul(B0,t[1])
    if add(sq(den[0]),mul(s2,sq(den[1])))[0]<=.0001:return 2
    q=cdiv((add(Y,Vx[0]),Vx[1]),den,s2)
    a=cmul(q,t,s2)
    for P in (a,q,V):
        if max(-P[0][0],P[0][1],-P[1][0],P[1][1])>1000.:return 2
    a2=square(a,s2);q2=square(q,s2);v2=square(V,s2)
    fa=cmul(square(a2,s2),cmul(a2,a,s2),s2)
    fq=cmul(square(q2,s2),cmul(q2,q,s2),s2)
    fv=cmul(square(v2,s2),cmul(v2,V,s2),s2)
    j=7
    for l in range(7):
        while j<jj[l]:
            fa=cmul(fa,a2,s2);fq=cmul(fq,q2,s2);fv=cmul(fv,v2,s2);j+=2
        xx=1. if m==0 else cb[l] if m==1 else cc[l] if m==2 else cd[l]
        A=add(sub(mul(fa[1],(cb[l]-1.e-13,cb[l]+1.e-13)),mul(fv[1],(xx-1.e-13,xx+1.e-13))),mul(fq[1],(cf[l]-1.e-13,cf[l]+1.e-13)))
        if A[0]>0 or A[1]<0:return 0
    return 1
@jit
def xy_go(x0,x1,y0,y1,z0,z1,mode,limit,lim):
    count=0;hits=np.zeros((300,6));nhit=0;lev=0
    stack=[(x0,x1,y0,y1,z0,z1,0)]
    while len(stack) and count<limit and nhit<300:
        a,b,c,d,e,f,h=stack.pop()
        count+=1;lev=max(lev,h)
        v=xy_test((a,b),(c,d),(e,f),mode)
        if v==0:continue
        if h>=lim:
            hits[nhit,0]=a;hits[nhit,1]=b;hits[nhit,2]=c;hits[nhit,3]=d;hits[nhit,4]=e;hits[nhit,5]=f
            nhit+=1;continue
        X=(b-a)/(1+a);Y=(d-c);Z=(f-e)*2
        if X>=Y and X>=Z:
            t=(a+b)*.5
            stack.append((a,t,c,d,e,f,h+1));stack.append((t,b,c,d,e,f,h+1))
        elif Y>=Z:
            t=(c+d)*.5
            stack.append((a,b,c,t,e,f,h+1));stack.append((a,b,t,d,e,f,h+1))
        else:
            t=(e+f)*.5
            stack.append((a,b,c,d,e,t,h+1));stack.append((a,b,c,d,t,f,h+1))
    return count,len(stack),lev,hits[:nhit]





from flint import acb,arb,ctx
from bg_reverse import B,G,r,g,check
from bg_reverse import box as _oldbox
C=2*r.cos()
D=g-1
J=arb("4.418")
d=B+G
gp=arb("3.9562")
boxes=[(890,200),(850,230),(820,250),(760,300),(720,325),(670,350),(630,375),(590,400),
       (540,425),(490,450),(430,480),(375,500),(320,520),(255,540),(180,560),(40,580)]

def test(x,u,R,vertical=False):
    y=x+arb(".27")*u
    a=(7-6*u)*r
    z=acb(y,a)
    A=(D*x.cosh()+z.cosh())*R
    p=(D*x.sinh()+z.sinh())*R
    t=(D*D+1+2*D*acb(arb(".27")*u,a).cosh())*R*R
    if vertical:
        z=acb(x,2*r*u)
        A=R*G*z.cosh()
        p=R*G*z.sinh()
        t=(R*G)**2
    m=(B*B+2*B*A+t).sqrt()
    E=((m+(B*B-t)/m)/2).real
    F=((m-(B*B-t)/m)/2).real
    K=(B*p/m).imag
    gp=arb("3.9562") if m.real>2 else g
    if not (m.real>gp-2 and E<2 and F<gp and (2-E)*(gp-F)-K*K>arb(".0001")):return False
    return True

def jld(x,u,i,j):
    y=x+arb(".27")*u
    a=(7-6*u)*r
    ar=D*x.cosh()+y.cosh()*a.cos()
    pr=D*x.sinh()+y.sinh()*a.cos()
    tr=D*D+1+2*D*(arb(".27")*u).cosh()*a.cos()
    L=(i+B-j)/2
    v0=-L*y.tanh()
    v1=-D*(arb(".27")*u).sinh()/y.cosh()
    v=v0+v1
    return (-tr-2*pr*v1+j*v1*v1/(B-L)<0 and
            i*(j-B)-tr-2*L*ar-2*pr*v+j*v*v/(B-L)>arb(".03"))

def split(lo,hi):
    return arb(lo+hi,hi-lo)/2000000

def verify_path():
    def visit(a,b,c,d0,e,f,lev=0):
        check(lev<64)
        x=split(a,b);u=split(c,d0);R=split(e,f)
        if test(x,u,R,vertical):return 1,lev
        X=b-a;Y=(d0-c)/2;Z=(f-e)*3
        if X>=Y and X>=Z:
            m=(a+b)//2
            P=visit(a,m,c,d0,e,f,lev+1)
            Q=visit(m,b,c,d0,e,f,lev+1)
        elif Y>=Z:
            m=(c+d0)//2
            P=visit(a,b,c,m,e,f,lev+1)
            Q=visit(a,b,m,d0,e,f,lev+1)
        else:
            m=(e+f)//2
            P=visit(a,b,c,d0,e,m,lev+1)
            Q=visit(a,b,c,d0,m,f,lev+1)
        return P[0]+Q[0]+1,max(P[1],Q[1])
    vertical=True
    print("start",*visit(720000,890000,0,1000000,0,1000000),flush=True)
    vertical=False
    print("path",*visit(720000,890000,0,1000000,0,1000000),flush=True)
    for n in range(720,890):
        x=split(n*1000,(n+1)*1000)
        check(jld(x,arb(1),g,J))
        for k in range(200):
            check(jld(x,split(k*5000,(k+1)*5000),g,d))
    print("JLD pass",flush=True)


def tgt():
 from bg_five import B,G,X,E,O,mul,pw,add,gcd,scale,power,t,u,sp,prod,r,coeff,quotient,z,value,mod,inv,val,chi
 Y=mul(X,[G,-E])
 V=[-prod(B,B),G]
 L=[G,-E]
 # two A have sum L product Y/V
 H=[]
 for j in [7,11,13,17,19,23,29]:
  P=[]
  for (a,b),f in sp.Poly(power(2)[j],t,u).terms():
   P=add(P,scale(mul(mul(pw(L,a),pw(Y,b)),pw(V,j//2-b)),int(f)*E))
  P=add(P,mul(pw(V,j//2),[-r(6,j)]+[O]*(j-1)+[coeff(2,j)]))
  H=gcd(H,P);print(j,len(H)-1)
 check(len(H)==5)
 for n,a,c in [(1,5,-7),(5,-5,-3),(-1,-5,7),(-5,5,3)]:
  q=prod(B,z(n))
  check(not value(H,q) and value(V,q) and value(Y,q))
  check(z(a)+z(c)==G-q and z(a+c)==prod(value(Y,q),inv(value(V,q))))
  for j0 in [-1,1,*chi]:check((z(a*j0)+z(c*j0)+r(2,j0)*z(n*j0)-r(6,j0))%mod==O)
  H=quotient(H,[-q,E])
 check(H==[E])
 for n in (1,2):check(coeff(n,7)!=coeff(6,7))
 for h in (3,5,7):
  check(val(((G-z(h))*(G-z(-h)))%mod)>arb("2.28")**2)
 print("preimages PASS")

def verify():
    from af_known import val,r as mass
    from bg_ad import go as bd
    from bg_six import rk3
    import bg_reverse
    tgt()
    rk3(True)
    check(G*G<arb("10.36") and G<2*B)
    check(arb(".89").sinh()<arb(1.02) and (r*arb("5.8")).sin()<arb(.62))
    check(arb(.01)<arb(".01").sinh() and d-2<arb(2.837))
    check(arb(2.4184)<arb("12.905")/arb("5.33617"))
    check((r*arb("1.2")).sin()>arb(.12))
    check(arb(D0[0])<D<arb(D0[1]) and arb(B0[0])<B<arb(B0[1]) and arb(F[0])<G<arb(F[1]))
    check(arb(1.191)**2>d-1-arb("2.4184") and arb(.115)**2>d-D-arb("2.4184"))
    for l,a,b,c in zip(jj,cb,cd,cf):
        for idx,v in [(2,a),(4,b),(6,c)]:
            check(arb(float(v-1.e-13))<val(mass(idx,int(l)))<arb(float(v+1.e-13)))
    for idx,h in enumerate([3,7]):
        x=G-acb(0,r*h).exp()
        check(arb(float(mf[idx]-1.e-13))<abs(x)<arb(float(mf[idx]+1.e-13)))
        check(abs(x.arg())<r*arb("2.53"))
        for l,n in enumerate(jj):
            q=(val(mass(6,int(n)))-acb(0,r*h*int(n)).exp())*(abs(x)/x)**int(n)
            for a,b in [(q.real,fr[idx,l]),(q.imag,fi[idx,l])]:
                check(arb(float(b-1.e-12))<a<arb(float(b+1.e-12)))
    check((r*arb("8.33")).sin()<arb(.79))
    for mode in [0,1,16,17,6,7,22,23]:
        n,L,H,M=xy_go(.01,1.02,.12,.62,.0,(1.191,.895,.655,.115)[(mode//2)%4],mode,5000000,54)
        print("XY",mode,n,H,L,len(M),flush=True)
        check(L==0 and not len(M))
    for mode in [0,1,16,17]:
        n,L,H,M=bd(.01,1.02,0.,.79,2.4184,2.837,mode,5000000,63)
        print("BD",mode,n,H,L,len(M),flush=True)
        check(L==0 and not len(M))
    for mode in range(8):
        for s0 in (0,16):
            n,L,H,M=go(.01,1.02,0.,.79,2.4184,2.837,mode+s0,5000000,63)
            print("mixed",mode+s0,n,H,L,len(M),flush=True)
            check(L==0 and not len(M))
    check(gp<min(1+2*B*(4*r).cos(),2*C,2+C,4,B+D) and gp>2+B)
    print("constants PASS")
    save=bg_reverse.g
    try:
        bg_reverse.g=gp
        for x,h in boxes:
            print(x,h,*_oldbox(0,x*1000,0,h*10000),flush=True)
    finally:
        bg_reverse.g=save
    verify_path()
    print("PASS")
if __name__=="__main__":verify()
