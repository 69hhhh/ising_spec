"""Local DD -> eighth mass. Exact algebra over Q(zeta_60), gaps in Arb."""
from af_known import (P,r,z,mod,inv,check,sub,mul,scale,gcd,val,chi,add,
                      prod,quotient,O,E,X,interpolate,Syl,prime,red,remgcd,fmpz)
from ward_pairs import C,arb
A,B,C3,D,F,G,H,M=[r(i) for i in range(1,9)]

from ward_pairs import conj,rem
def goal(j):return (r(4,j)+prod(r(2,j),z(j)))%mod
M=goal(1);N=conj(M)
def coeff(i,j):return prod(r(i,j),inv((r(i)**j)%mod))
def pair(i,k):
    u,v=r(i),r(k)
    a=[(u*u)%mod];b=[(-(M*M+u*u-v*v)*inv(N))%mod]
    q=a+b+[E]
    out=[]
    for j in (7,11):
        P1=P2=[E]
        for _ in range(j):
            P1=mul(P1,X);P2=mul(P2,[M,-E])
        f=sub(add(scale(P1,coeff(i,j)),scale(P2,coeff(k,j))),[goal(j)])
        out.append(len(gcd(q,f))-1)
    print('pair',i,k,out)
    check(0 in out)
def triple(i):
    Y=r(i)
    b=[M,-E];d=[(-Y*Y)%mod,N]
    a,c=[2*E],b
    L=[E];p=[]
    for j in range(2,12):
        a,c=c,sub(mul(c,mul(b,d) if j%2==0 else b),mul(a,mul(b,X)))
        if j%2==0:L=mul(L,d)
        if j in (7,11):
            p.append(sub(c,mul(L,[goal(j)]+[O]*(j-1)+[-coeff(i,j)])))
    deg=tuple(len(q)-1 for q in p)
    print(deg,len(gcd(*p))-1)
    print('triple AA',i,deg)
def table(i,v):
    b=M-v
    d=[O,(N*v-r(i)**2)%mod]
    t=[O,v];R={}
    a=[[3*E],[b],sub([prod(b,b)],scale(d,2*E))]
    for j in range(3,14):
        a.append(add(sub(scale(a[-1],b),mul(d,a[-2])),mul(t,a[-3])))
        if j in (7,11,13):
            R[j]=add(a[-1],[(coeff(i,j)*v**j-goal(j))%mod])
    return R
def four(i):
    Y=r(i)
    rows=[table(i,k*E) for k in range(82)]
    vals=[]
    for j in [11,13]:
        n=3*j+(j//2)*7
        T=interpolate([Syl(h,j) for h in rows[:n+1]])
        print('AAAY',i,'eliminate with',j,'degree',len(T)-1)
        print("deg",len(T)-1)
        for _ in range(3):
            T=quotient(T,[-prod(Y,Y),N])
            T=quotient(T,[-prod(M,prod(Y,Y)),(M*N+Y*Y-E)%mod,-N])
        vals.append(T)
    remgcd(*vals)
    h=table(i,prod(prod(Y,Y),inv(N)))
    check(gcd(h[7],h[11])==[E])
    print('reduced resultants coprime, exceptional point checked')
for i in (1,2,3):triple(i)
four(1)

