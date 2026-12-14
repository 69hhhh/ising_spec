"""Interval tests for the AD four-disk reflection curve. See ad4_region.tex."""
from flint import arb as A, acb as C, ctx
ctx.prec=192
g=A.pi()/30;B=2*(6*g).cos();D=2*B*(7*g).cos()
b,c,d,H=A(2),A('2.618'),A('2.753'),A('4.61')
rules=[7,11,13,17]
bet={s:2*(s*6*g).cos() for s in rules}
def require(x):
    if not x: raise ArithmeticError
def norm(x,y):return (x*x+y*y).sqrt()
def path(t):
    k=(t*g).sin();a=(t*g).cos()
    l=A('1.0005')/(3-2*a)
    return a,k,B+2*a,-l,2*k*l
def triangle(t,h):
    a,k,m,x,y=path(t)
    e=h/2-B/2+(m-h)*x/2
    return e,h-e,k+(m-h)*y/2
def surplus(t,h,i,j):
    e,f,k=triangle(t,h)
    return (i+j-h)/2-norm(e-h/2-(i-j)/2,k)
def check():
    low=[A(10)]*9
    for i in range(80000,105000):
        t=A(i).union(A(i+1))/10000
        a,k,m,x,y=path(t)
        require(x<0 and y>0 and x>A('-.603') and y<A('.896'))
        require(norm(x,y)**2<A('1.17') and (x*x+y*y-1)<(x*x) and (x*x+y*y-1)<(y*y))
        u=[surplus(t,H,b,c)]
        for j,l in [(b,d),(c,c)]:
            u.extend([surplus(t,h,j,l) for h in (d,H)])
            u.extend([(j+l-h)/2-norm(-(B+j-l)/2,k) for h in (m,d)])
        for n,v in enumerate(u):
            if v.lower()<low[n]:low[n]=v.lower()
    print('Lower bounds:',*(v.str(10) for v in low))
    require(min(low)>A('.00008'))
    t=A('10.5')
    print('Initial value',surplus(t,d,b,c))
    require(surplus(t,d,b,c)>0)
    a,k,m,_,_=path(A('14.5'))
    require(1+norm(B+a,A('.0675'))<(c+d)/2)
check()

def test(m,h,need=3):
    e,f,k=triangle(m,h)
    t=e*e+k*k;v=f*f+k*k
    if not (t>A('.1') and t<A('3.99999') and v>A('.5') and v<(1+B)**2 and k>0): return need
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
count=0;md=0
def rec(a,b,c,d,lv,need):
    global count,md
    count+=1;md=max(lv,md)
    m=A(a).union(A(b))/den;h=A(c).union(A(d))/den
    k=test(m,h,need)
    
    if not k:return
    if lv>42:
        print('bad',m,h,k,triangle(m,h),count);raise RuntimeError
    if b-a>=d-c:
        j=(a+b)//2;rec(a,j,c,d,lv+1,k);rec(j,b,c,d,lv+1,k)
    else:
        j=(c+d)//2;rec(a,b,c,j,lv+1,k);rec(a,b,j,d,lv+1,k)
den=1000*2**24
rec(8000*2**24,10500*2**24,2753*2**24,4610*2**24,0,3)
print('PASS: rank or nonreal charge, nodes and depth',count,md)



