from dd_eight import *
from af_known import nmod_poly
def L(j):
    a=[2*E];b=[E]
    for k in range(2,j+1):a,b=b,sub(b,mul(X,a))
    return b
def table4(i,v):
    q={}
    for j in (7,11,13):
        q[j]=sub(L(j),[(coeff(i,j)*v**j+coeff(4,j)*(E-v)**j)%mod])
    return q
def find4(i):
    rows=[table4(i,k*E) for k in range(82)]
    vals=[]
    for j in [11,13]:
        n=3*j+(j//2)*7
        T=interpolate([Syl(h,j) for h in rows[:n+1]])
        vals.append(T)
    p=prime
    def red1(pol):return nmod_poly([red(k) for k in pol],p)
    R=red1(vals[0]).gcd(red1(vals[1]))
    print(i,[len(t)-1 for t in vals],R.factor())
    c={}
    for w in range(60):
        a=prod(r(i),z(w));v=prod(a,inv(a+D))
        if not R(red(v)):c[w]=red(v)
    print(c,'0,1',R(0),R(1))
for i in (1,2):find4(i)
