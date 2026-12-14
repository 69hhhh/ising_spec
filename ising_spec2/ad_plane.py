"""AD mixed three-point transform with a local output of gap d.

All decision tests are certified Arb/Acb enclosures. Units: first mass 1.
The output collapse at an atom involves an additional magnetic overlap.
"""
from flint import arb as A, acb as C, ctx
ctx.prec=192
g=A.pi()/30; B=2*(6*g).cos(); D=2*B*(7*g).cos()
b,c,d=A('1.9999'),A('2.618'),A('2.753')
Q=(-A('.65'), A('.964'))
a=(b+c-d)/2
rules=[7,11,13,17]
bet={s:2*(s*6*g).cos() for s in rules}
def require(test):
    if not test:raise ArithmeticError('failed interval inequality')
def norm(x,y):
    return (x*x+y*y).sqrt()
def vector(m):
    u=(1-D*D)/(2*m)
    return u,(1-(m/2+u)**2).sqrt()
def triangle(m,h):
    u,v=vector(m)
    e=h/2+u+(m-h)*Q[0]/2
    return e,h-e,v+(m-h)*Q[1]/2
def surplus(m,h,i,j):
    e,f,k=triangle(m,h)
    return (i+j-h)/2-norm(e-h/2-(i-j)/2,k)
def check():
    require(norm(*Q)<A('1.164'))
    require(A('1.9')>D-1 and A('3.25')<1+D)
    require((1+B)**2>A('6.84') and (1-B)**2<A('.5'))
    low=[A(10)]*6
    for j in range(20000,32500):
        m=A(j).union(A(j+1))/10000
        if j<30000:
            u=min(A('.8'),A(j)/10000-A('1.54'))
            v,w=A('1.53'),A('.68')
        else:u,v,w=A('.99'),A('1.63'),A('.37')
        require(norm(u,w)<b-a and norm(v,w)<c-a and u+v<m)
        l,k=vector(m)
        budgets=[a-norm(l-(u-v)/2,k-w)-A('.582')*(m-u-v),
                 surplus(m,4,b,c)]
        for h in (d,A(4)):
            budgets.extend([surplus(m,h,b,d),surplus(m,h,c,c)])
        for i,x in enumerate(budgets):
            require(x>A('.001'))
            if x.lower()<low[i]:low[i]=x.lower()
    print('12500 intervals. Short, high, (bd,cc) at h=d,4, margins:',
          *(x.str(10) for x in low))
    for m in (A(2),A('3.25')):
        u,v=vector(m)
        for h in (d,A(4)):
            require(surplus(m,h,b,c)>A('.005'))
        print('old margin at endpoints h=d,4 for m=',m,
              *(surplus(m,h,b,c).str(10) for h in (d,A(4))))
    # At the left endpoint the full separated integral converges.
    m=A(2);u,v=vector(m)
    p,q,w=A('.47'),A('1.53'),A('.68')
    require(norm(p,w)<b-a and norm(q,w)<c-a and
            norm(u-(p-q)/2,v-w)<a)
check()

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
rec(2000*2**24,3250*2**24,2753*2**24,4000*2**24,0,3)
print('PASS: rank or nonreal charge, nodes and depth',count,md)


