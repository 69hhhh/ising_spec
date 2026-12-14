"""BD vs AY interval elimination and AD branch path checks. See bg_ad.tex."""
from ac_cone import jit,math,np,add,sub,mul,div,neg,sq,rt,square,cmul,cdiv,ONE,TWO,jj
B0=(1.61803398874989,1.61803398874990)
cb=2*np.cos(np.pi*jj/5)
cd=cb*2*np.cos(np.pi*jj*7/30)
D0=(2.40486717237205,2.40486717237208)

@jit
def check1(r,t0,p,mode):
    X=ONE
    Y=p
    F=D0;cf=cd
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
        xx=1.
        A=add(sub(mul(fa[1],(cb[l]-1.e-13,cb[l]+1.e-13)),mul(fv[1],(xx-1.e-13,xx+1.e-13))),mul(fq[1],(cf[l]-1.e-13,cf[l]+1.e-13)))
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





from flint import acb,arb,ctx
from bg_reverse import B,G,r,g,check
from bg_reverse import box as _oldbox
C=2*r.cos()
D=g-1
J=arb("4.418")
d=B+G
gp=B+C
boxes=[(890,120),(830,150),(780,175),(720,200),(670,225),(610,250),
       (540,275),(470,300),(390,325),(290,350),(140,375),(80,380)]

def test(x,u,R,vertical=False):
    y=x+arb(".3")*u
    a=(7-6*u)*r
    z=acb(y,a)
    A=(D*x.cosh()+z.cosh())*R
    p=(D*x.sinh()+z.sinh())*R
    t=(D*D+1+2*D*acb(arb(".3")*u,a).cosh())*R*R
    if vertical:
        z=acb(x,2*r*u)
        A=R*G*z.cosh()
        p=R*G*z.sinh()
        t=(R*G)**2
    m=(B*B+2*B*A+t).sqrt()
    E=((B*B+B*A)/m).real
    F=((B*A+t)/m).real
    K=(B*p/m).imag
    if not (m.real>gp-2 and E<2 and F<gp and (2-E)*(gp-F)-K*K>arb(".0001")):return False
    return True

def jld(x,u,i,j):
    y=x+arb(".3")*u
    a=(7-6*u)*r
    ar=D*x.cosh()+y.cosh()*a.cos()
    pr=D*x.sinh()+y.sinh()*a.cos()
    tr=D*D+1+2*D*(arb(".3")*u).cosh()*a.cos()
    L=(i+B-j)/2
    v0=-L*y.tanh()
    v1=-D*(arb(".3")*u).sinh()/y.cosh()
    v=v0+v1
    return (-tr-2*pr*v1+j*v1*v1/(B-L)<0 and
            i*(j-B)-tr-2*L*ar-2*pr*v+j*v*v/(B-L)>arb(".03"))

def split(lo,hi):
    return arb(lo+hi,hi-lo)/2000000

def verify_path():
    def visit(a,b,c,d0,e,f,lev=0):
        check(lev<42)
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
    print("start",*visit(410000,720000,0,1000000,0,1000000),flush=True)
    vertical=False
    print("path",*visit(410000,720000,0,1000000,0,1000000),flush=True)
    for n in range(410,720):
        x=split(n*1000,(n+1)*1000)
        check(jld(x,arb(1),g,J))
        for k in range(200):
            check(jld(x,split(k*5000,(k+1)*5000),g,d))
    print("JLD pass",flush=True)
def verify():
    from af_known import val,r as mass
    check(arb(".89").sinh()<arb(1.02) and (r*arb("5.8")).sin()<arb(.58))
    check(arb(.01)<arb(".01").sinh() and d-2<arb(2.837))
    check(arb(2.4184)<arb("12.905")/arb("5.33617"))
    check(arb(D0[0])<D<arb(D0[1]) and arb(B0[0])<B<arb(B0[1]))
    for l,a,b in zip(jj,cb,cd):
        for idx,v in [(2,a),(4,b)]:
            check(arb(float(v-1.e-13))<val(mass(idx,int(l)))<arb(float(v+1.e-13)))
    for idx in (0,1,16,17):
        n,L,H,M=go(.01,1.02,0.,.58,2.4184,2.837,idx,3000000,55)
        print("BD",idx,n,H,L,len(M),flush=True)
        check(L==0 and not len(M))
    check((arb(".89").tanh())**2<arb(".51"))
    check((arb("2.989")+G-arb("3.418"))/2<arb("1.395"))
    check(G-arb("1.395")>arb("1.82"))
    check(arb(".51")*J*(arb("1.395")/arb("1.82")+arb("1.395")**2/(2*arb("1.82")**2))<arb("2.989"))
    check(g<gp<2+B and gp<B+g and gp<1+2*B*(4*r).cos())
    check(gp<2+2 and gp<2*C and g>1+D-arb(".001"))
    check(B+D>d-1 and B+1>d-D)
    print("constants pass")
    import bg_reverse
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


