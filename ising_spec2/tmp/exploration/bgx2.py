"""Real charge exclusion with both thresholds for BG. See bg_cone.tex."""
from ac_cone import jit,math,np,add,sub,mul,div,neg,sq,rt,square,cmul,cdiv,ONE,TWO,jj
F=(3.21834045852365,3.21834045852368)
B0=(1.61803398874989,1.61803398874990)
cc=2*np.cos(np.pi*jj/30)
cb=2*np.cos(np.pi*jj/5)
cd=cb*2*np.cos(np.pi*jj*7/30)
cf=cc*cb
from ac_cone import C
D0=(2.40486717237205,2.40486717237208)
I2=(2.61799999999999,2.61800000000001)

@jit
def check1(r,t0,p,mode):
    m=(mode//2)%4
    X=ONE if m==0 else B0 if m==1 else C if m==2 else D0
    d=sq(p);Y=sub(sub(add(B0,F),X),d)
    if Y[1]<2.4184:return 0
    r2=sq(r);H=rt(add(ONE,r2))
    if mode&8:
        K=t0;s2=sub(ONE,sq(K));s=rt(s2)
    else:
        s=t0;s2=sq(s);K=rt(sub(ONE,s2))
    BG=mul(F,B0)
    if mul(add(TWO,mul(B0,K)),F)[1]<mul(sub((4.,4.),sq(B0)),H)[0]:return 0
    I2=(2.98899999999999,2.98900000000001) if m==2 else (2.61799999999999,2.61800000000001)
    L=div(add(sub(I2,B0),d),TWO)
    U0=sub(F,L)
    J=add(X,Y)
    V0=sq(div(mul(L,r),H))
    R0=add(sub(sub(mul(I2,sub(B0,d)),sq(B0)),div(mul(B0,mul(K,mul(TWO,L))),H)),div(mul(J,V0),U0))
    if R0[0]>0:return 0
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
    t=(mul(K,T),T)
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




from time import perf_counter
if __name__=='__main__':
 for i in [12,13,8,9,10,11,14,15]:
    t=perf_counter()
    l,h=(0.,.9) if i<8 else (-.98,.45)
    n,L,D,M=go(.01,8.4,l,h,0.,(1.191,.895,.655,.115)[(i//2)%4],i,11000000,66)
    print('mode',i,'boxes',n,'depth',D,'remaining',L,'undecided',len(M),M[:1],perf_counter()-t,flush=True)
