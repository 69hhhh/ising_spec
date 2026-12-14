"""Interval tests, units m1=1. Derivatives with respect to sqrt(s)."""
from flint import arb as A, acb as C, ctx
ctx.prec=192
g=A.pi()/30; B=2*(6*g).cos(); D=2*B*(7*g).cos(); G=2*B*g.cos()
sigB=2*(42*g).cos();sigD=2*sigB*(49*g).cos()
def ck(x):
    if not x:raise ArithmeticError
def test(m,legs,sig):
    z=[];dz=[]
    for i in (0,2):
        x,y=legs[i:i+2]
        e=(m*m+x*x-y*y)/(2*m);k=(x*x-e*e).sqrt()
        r=(m-e)/m;v=-e*r/k
        s=1-i
        z.extend([C(s*e,-k),C(s*(m-e),k)])
        dz.extend([C(s*r,-v),C(s*(1-r),v)])
    dt=2*((z[0]+z[2]).conjugate()*(dz[0]+dz[2])).real
    dw=sum(7*w*(x/b)**6*y/b for w,x,y,b in zip(sig,z,dz,legs))
    print('t derivative',dt.str(10),'Ward derivative',dw.str(10))
    ck(0 not in dt and 0 not in dw)
test(D,[1,B,B,B],[1,sigB,sigB,sigB])
test(D,[1,B,1,D],[1,sigB,1,sigD])
test(G,[1,D,1,D],[1,sigD,1,sigD])
k=A(1)/2;delta=2*(8*g).sin();b=A(2);c=A('2.618')
x=(b+c-G)/2-(((b-c+delta)/2)**2+k*k).sqrt()
ck(x>A('.03'))
print('AD long time slack',x.str(10))
