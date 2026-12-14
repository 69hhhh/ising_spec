"""BD vs AY interval elimination and AD branch path checks. See bg_ad.tex."""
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
        xx=1.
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






for i in range(8):
 for j in [0,16]:
  n,L,D,H=go(.01,1.02,.0,.79,2.4184,2.837,i+j,5000000,63)
  print(i+j,n,L,D,len(H),H[:2],flush=True)
