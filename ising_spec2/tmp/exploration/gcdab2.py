import sympy as s
X,Y=s.symbols('x y')
# model B=8 mod p such that B^2=B+1, p=11 B=8 or 4. use p>1e5 and mod. 
p=1000033
while not s.isprime(p) or p%60!=1:p+=1
z=pow(int(s.primitive_root(p)),(p-1)//60,p)
B=(pow(z,6,p)+pow(z,-6,p))%p
print(p,z,B)
def C(n):return (pow(z,6*n,p)+pow(z,-6*n,p))%p
from flint import nmod_mpoly_ctx
ctx=nmod_mpoly_ctx.get(('X','Y'),p)
X,Y=ctx.gens()
def poly(x):return x+0*X
def rel(j,i):
    # plus roots = X,Y*B. minus T=2B-X-B*Y, U=(2B*X*Y-Y-B*X)/(X*Y). m=1 or B
    q=C(j)
    T=poly(2*B-X-B*Y)
    U=poly(2*B*X*Y-Y-B*X);D=poly(X*Y)
    m=[0,1,B][i]
    # minus roots C/Dd, Dd=U, C²-(TU+(1-m²)D)C+TUD=0
    a=T*U+(1-m*m)*D;b=T*U*D
    def mul(u,v):
        x,y=u;r,t=v
        return x*r-b*y*t,x*t+y*r+a*y*t
    def power(u):
        v=(poly(1),poly(0))
        for k in range(j):v=mul(v,u)
        return v
    h=power((poly(0),poly(1)))
    g=power((T*U,poly(-1)))
    L=(q*pow(m,-j,p))%p if i==2 else 1
    r=(poly(X**j+q*Y**j-2*q)*U**j+h[0]+L*g[0]);t=h[1]+L*g[1]
    return r*r+t*(a*r+b*t)
for i in [1,2]:
 a=rel(7,i);b=rel(11,i)
 h=a.gcd(b)
 print('i',i,'degrees',h.total_degree(),flush=True)
 for d in (X,Y,Y-1,2*B*X*Y-Y-B*X):
    n=0
    while not h%poly(d):
        h=h//poly(d);n+=1
    print(d,n)
 print('residual',h.total_degree(),str(h)[:320])
 for k in (2,4):print('k',k,'val',h(pow(z,-k,p),1))


