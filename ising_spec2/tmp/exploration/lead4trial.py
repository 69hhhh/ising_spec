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
    for u0 in c:
        a=prod(r(i),z(u0));v=prod(a,inv(a+D))
        q=table4(i,v)
        g=gcd(gcd(q[7],q[11]),q[13])
        count=0
        for t in vals:
            from ward_pairs import rem
            count=0
            while not rem(t,[-v,E]):t=quotient(t,[-v,E]);count+=1
        from itertools import permutations
        mat=[]
        for j in [7,11,13]:
            mat.append([[a*b for a,b in enumerate(L(j))][1:],[j*prod(coeff(i,j),v**(j-1)%mod)],[j*prod(coeff(4,j),(E-v)**(j-1)%mod)]])
        det=[]
        for x,y,w in permutations(range(3)):
            det=add(det,scale(mul(mat[0][x],mul(mat[1][y],mat[2][w])),E if (y-x)%3==1 else -E))
        print(u0,len(g)-1,count,len(gcd(g,det))-1,g[0]==O)
    print(c,'0,1',R(0),R(1))
for i in (1,2):find4(i)


