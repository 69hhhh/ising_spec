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
print('PASS: large ellipse and real negative edge.')
