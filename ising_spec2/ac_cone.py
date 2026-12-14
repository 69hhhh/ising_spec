"""Reality obstruction for all unseen AC -> AY branches.
Intervals use IEEE binary64 with no fast math. The last test checks every
closed subbox. Any undecided leaf is a failure, never a sample vote.
"""
import numba as nb, math
import numpy as np
jit=nb.njit
eps=4.e-15
ONE=(1.,1.)
TWO=(2.,2.)
ZERO=(0.,0.)
C=(1.98904379073654,1.98904379073656)
jj=np.array([7,11,13,17,19,23,29])
cc=2*np.cos(np.pi*jj/30)
@jit
def ball(a,b):
    if not (math.isfinite(a) and math.isfinite(b) and -1.e200<a<=b<1.e200):raise ArithmeticError('bad endpoints')
    return a-eps*abs(a)-1.e-200, b+eps*abs(b)+1.e-200
@jit
def add(x,y):return ball(x[0]+y[0],x[1]+y[1])
@jit
def neg(x):return (-x[1],-x[0])
@jit
def sub(x,y):return add(x,neg(y))
@jit
def mul(x,y):
    a=x[0]*y[0];b=x[0]*y[1];c=x[1]*y[0];d=x[1]*y[1]
    return ball(min(a,b,c,d),max(a,b,c,d))
@jit
def sq(x):
    if x[0]>=0:return ball(x[0]*x[0],x[1]*x[1])
    if x[1]<=0:return ball(x[1]*x[1],x[0]*x[0])
    return 0.,ball(0.,max(-x[0],x[1])**2)[1]
@jit
def div(x,y):
    if not y[0]>0:raise ArithmeticError('zero denominator')
    return mul(x,ball(1/y[1],1/y[0]))
@jit
def rt(x):return ball(math.sqrt(max(0.,x[0])),math.sqrt(max(0.,x[1])))
@jit
def cmul(x,y,s2):
    a,b=x;c,d=y
    return sub(mul(a,c),mul(s2,mul(b,d))),add(mul(a,d),mul(b,c))
@jit
def square(x,s2):
    a,b=x
    return sub(sq(a),mul(s2,sq(b))),mul(TWO,mul(a,b))
@jit
def cdiv(x,y,s2):
    a,b=y;d=add(sq(a),mul(s2,sq(b)))
    u,v=cmul(x,(a,neg(b)),s2)
    return div(u,d),div(v,d)
@jit
def check1(r,s,p,mode):
    r2=sq(r);s2=sq(s);d=sq(p);X=sub(C,d)
    H=rt(add(ONE,r2));K=rt(sub(ONE,s2))
    if mul(K,add(ONE,d))[1]<mul(H,sub(ONE,mul(TWO,d)))[0]:return 0
    hk=mul(H,K)
    D=div(add(mul(sq(C),sub(r2,s2)),mul(mul(d,add(C,X)),add(add(ONE,mul(C,hk)),div(mul(d,add(C,X)),(4.,4.))))),sq(X))
    I=div(mul(C,r),X)
    b=mul(I,s)
    b=max(0.,b[0]),b[1]
    inn=div(D,TWO)
    # R is sinh(U)
    def f(x,z):
        h=rt(add(sq(x),sq(z)))
        if x[0]>=0:return rt(add(x,h))
        return div(z,rt(sub(h,x)))
    R=f((inn[0],inn[0]),(b[0],b[0]))[0],f((inn[1],inn[1]),(b[1],b[1]))[1]
    if R[0]<=0:return 2
    B=rt(add(ONE,sq(R)))
    k1=div(add(mul(C,hk),div(mul(d,add(C,X)),TWO)),mul(X,B))
    i1=div(I,R)
    if mul(i1,s)[1]<.99:
        k2=rt(sub(ONE,mul(s2,sq(i1))))
        k1=max(k1[0],k2[0]),min(k1[1],k2[1],1.)
    if k1[0]>k1[1]:raise ArithmeticError('cosine intersection')
    U=add(B,R)
    T=add(H,r)
    t=(mul(K,T),T)
    if mode==1:U=div(ONE,U)
    V=mul(k1,U),mul(i1,neg(U) if mode==1 else U)
    q=cdiv((add(X,V[0]),V[1]),(add(C,t[0]),t[1]),s2)
    a=cmul(q,t,s2)
    # power table
    a2=square(a,s2);q2=square(q,s2);v2=square(V,s2)
    fa=cmul(square(a2,s2),cmul(a2,a,s2),s2)
    fq=cmul(square(q2,s2),cmul(q2,q,s2),s2)
    fv=cmul(square(v2,s2),cmul(v2,V,s2),s2)
    j=7
    for l in range(7):
        while j<jj[l]:
            fa=cmul(fa,a2,s2);fq=cmul(fq,q2,s2);fv=cmul(fv,v2,s2);j+=2
        A=add(sub(fa[1],fv[1]),mul(fq[1],(cc[l]-1.e-13,cc[l]+1.e-13)))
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
def verify():
    from flint import arb as A,ctx
    ctx.prec=128
    def check(b):
        if not b:raise ArithmeticError("uncertified interval")
    gamma=A.pi()/30
    c=2*gamma.cos()
    check(C[0]<c and c<C[1])
    for j,x in zip(jj,cc):
        y=2*(int(j)*gamma).cos()
        check(A(float(x-1.e-13))<y and y<A(float(x+1.e-13)))
    d=c-A("1.753")
    lower=(1-2*d)/(1+d)
    check(A(".031").sinh()>A(.03) and d.sqrt()<A(.486))
    check(lower>A(".426") and (1/lower**2-1).sqrt()<A(2.2))
    check((1-lower**2).sqrt()<A(.91))
    print("lower bound on cos(theta)/cosh(u)",lower.str(15),flush=True)
    for mode in (0,1):
        count,left,lev,hits=go(.03,2.2,0.,.91,0.,.486,mode,5000000,60)
        print("root",mode,"boxes",count,"depth",lev,"remaining",left,"undecided",len(hits),flush=True)
        check(left==0 and len(hits)==0)

if __name__=="__main__":verify()
