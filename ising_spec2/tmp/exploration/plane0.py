from flint import arb as A,acb as C,ctx
import sys,time
ctx.prec=110
g=A.pi()/30;B=2*(6*g).cos();D=2*B*(7*g).cos()
b,c,d=A('1.9999'),A('2.618'),A('2.753')
delta=(b-c)/2;T=A('1.16');G=(b+c)/2
rules=[7,11,13,17]
bet={s:2*(s*6*g).cos() for s in rules}
def vector(m):
    u=(1-D*D)/(2*m)
    v=(1-(m/2+u)**2).sqrt()
    r=((u-delta)**2+v*v).sqrt()
    return u,v,r,(u-delta)/r,v/r
def triangle(m,h):
    u,v,r,f,j=vector(m)
    R=r+(m-h)*T/2
    # first temporal, second temporal, transverse
    return h/2+delta+R*f,h/2-delta-R*f,R*j
def test(m,h,need=3):
    e,f,k=triangle(m,h)
    t=e*e+k*k;v=f*f+k*k
    if not (t>A('.1') and t<A('3.96') and v>A('.5') and v<A('6.84') and k>0): return need
    alpha=C(e,-k).arg();beta=C(f,k).arg()
    a=(t.sqrt()/2).acos()
    j=((v+1-B**2)/(2*v.sqrt())).acos()
    o=((v-1+B**2)/(2*B*v.sqrt())).acos()
    for sign in [-1,1]:
        mask=(3+sign)//2
        if not mask&need:continue
        theta=beta+sign*j;phi=beta-sign*o
        def imag(s):
            return 2*(s*alpha).sin()*(s*a).cos()+(s*theta).sin()+bet[s]*(s*phi).sin()
        if any(0 not in imag(s) for s in rules):
            need^=mask
            continue
        # derivative criterion at four momenta
        z=[C(0,l).exp() for l in (alpha+a,alpha-a,theta,phi)]
        zz=[a**-2 for a in z]
        def row(s):
            col=[a**(s-1) for a in z]
            col[-1]*=bet[s]/B
            return [(col[i]-col[0]) for i in (1,2,3)]
        def cross(x,y):return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]
        def dot(x,y):return sum(i*j for i,j in zip(x,y))
        A0=[zz[i]-zz[0] for i in (1,2,3)]
        a1=row(7);a2=row(11);a3=row(13)
        if 0 not in dot(cross(A0,a1),a2) or 0 not in dot(cross(A0,a1),a3) or 0 not in dot(cross(A0,a2),a3):need^=mask
    return need
count=0;md=0;start=time.time()
def rec(a,b,c,d,lv,need):
    global count,md
    count+=1;md=max(lv,md)
    m=A(a).union(A(b))/den;h=A(c).union(A(d))/den
    k=test(m,h,need)
    if count%50000==0: print(count,md,m,h,round(time.time()-start,2),flush=True)
    if not k:return
    if lv>42:
        print('bad',m,h,k,triangle(m,h),count);raise RuntimeError
    if b-a>=d-c:
        j=(a+b)//2;rec(a,j,c,d,lv+1,k);rec(j,b,c,d,lv+1,k)
    else:
        j=(c+d)//2;rec(a,b,c,j,lv+1,k);rec(a,b,j,d,lv+1,k)
den=1000*2**24
rec(1900*2**24,3190*2**24,2753*2**24,4000*2**24,0,3)
print('PASS',count,md,time.time()-start)
