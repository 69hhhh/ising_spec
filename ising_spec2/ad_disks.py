"""Real triangles for the off-shell extension. Values use units A=1."""
from flint import arb as A,ctx
ctx.prec=192
g=A.pi()/30; B=2*(6*g).cos(); D=2*B*(7*g).cos()
b,c,d=A('1.9999'),A('2.618'),A('2.753')
delta=(b-c)/2;G=(b+c)/2
a=G-d/2; W=[A(i)/20 for i in range(20)]
def require(test):
    if not test:raise ArithmeticError('failed check')
def norm(u,v):
    return (u*u+v*v).sqrt()
def short(m,u,k,R):
    for w in W:
        y=((c-a)**2-w*w).sqrt()-A('.002')
        x=(((b-a)**2-w*w).sqrt()-A('.002')).min(m.lower()-y-A('.002'))
        if (norm(x,w)<b-a and norm(y,w)<c-a and x+y<m and
            norm(u-(x-y)/2,k-w)+R*(m-x-y)<a):return True
    return False
def test(e,k):
    if e*e+k*k>1:return True
    f=(D*D-k*k).sqrt()
    m=e+f;u=(e-f)/2
    if not short(m,u,k,A('.5')):return False
    gap=G-m/2-norm(u-delta,k)
    if gap>A('.01'):return True
    if not short(m,u,k,A('.582')):return False
    def plane(h,i,j):
        U=u-(m-h)*A('.325')
        K=k+(m-h)*A('.482')
        return (i+j-h)/2-norm(U-(i-j)/2,K)
    if not plane(4,b,c)>0:return False
    for h in (d,A(4)):
        if not (plane(h,c,c)>0 and plane(h,b,d)>0):return False
    if plane(d,b,c)>0:return True
    E=d/2+u-(m-d)*A('.325')
    K=k+(m-d)*A('.482')
    return (A('.44')<E<A('.515') and A('.68')<K<A('.87'))
C=[0,0]
N=2**23
def rec(i,j,l,r,n=0):
    C[0]+=1;C[1]=max(C[1],n)
    x=A(i).union(A(j))/N;y=A(l).union(A(r))/N
    if test(x,y):return
    if n>38:
        print('fail',x,y);raise RuntimeError
    if j-i>r-l:
        m=(i+j)//2
        rec(i,m,l,r,n+1);rec(m,j,l,r,n+1)
    else:
        m=(l+r)//2
        rec(i,j,l,m,n+1);rec(i,j,m,r,n+1)
rec(-N,N,0,N)
print('triangle cover, nodes, depth',*C)
require(A('2.5')*(b*b-1)/D>b+1)
require((A('2.5').acosh()*A('.8')).cosh()<b)
require(D*(A('2.5').acosh()*A('.2')).cosh()<c)
# Asymmetric causal split. v0 = .83*tanh(x) for cosh(x)=2.5.
s0=A('.83'); V=A('2.5'); q0=A('1.5');v0=s0*(1-1/V**2).sqrt()
rad=(norm(b,q0)-s0).min(norm(d,q0)-D+s0)
require(rad>A('1.56'))
require(rad**2-q0**2+2*q0*v0-s0**2-1-2*s0/V>A('.11'))
require(b>2*s0 and d>D)
require((d*d-1+V*V).sqrt()-V>D-2*s0)
require((b-1)*(b+1-D)>A('.59'))
print('PASS: large ellipse, shifted causal split and negative edge.')
from flint import acb as C
rules=[7,11,13,17]
bet={s:2*(s*6*g).cos() for s in rules}
def collar():
    m=A('1.93')
    u=(1-D*D)/(2*m)
    k=(1-(m/2+u)**2).sqrt()
    require(A('.001')<G-m/2-norm(u-delta,k)<A('.01'))
    require(G-d/2-norm(u-delta-A('.325')*(m-d),k+A('.482')*(m-d))>0)
    print('PASS: nonempty common collar at 1.93.')
collar()
def test(e,f,k,need=3):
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
def rec(box,lv,need):
    global count,md
    count+=1;md=max(lv,md)
    params=[A(j).union(A(k))/den for j,k in zip(box[::2],box[1::2])]
    E,K,h=params; e=E+A('.825')*(h-d); f=h-e;k=K-A('.482')*(h-d)
    if (b-e)*(c-f)>k*k and b>e and c>f:return
    mask=test(e,f,k,need)

    if not mask:return
    if lv>43:
        print('bad',*[l.str(14) for l in params],mask,e,f,k,flush=True);raise RuntimeError
    i=max(range(0,6,2),key=lambda i:box[i+1]-box[i])
    j=(box[i]+box[i+1])//2
    box1=box.copy();box1[i+1]=j;rec(box1,lv+1,mask)
    box2=box.copy();box2[i]=j;rec(box2,lv+1,mask)
den=1000*2**24
rec([x*2**24 for x in [440,515,680,870,2753,4000]],0,3)
print('PASS: charts on the three-variable box, nodes, depth',count,md)




