"""Local BD, gap and fibre tests for ABB. Exact algebra over Q(zeta_60), gaps in Arb."""
from af_known import (P,r,z,mod,inv,check,sub,mul,scale,gcd,val,chi,add,
                      prod,quotient,O,E,X,interpolate,Syl,prime,red,remgcd,fmpz)
from ward_pairs import C,arb
A,B,C3,D,F,G,H,M=[r(i) for i in range(1,9)]

from ward_pairs import conj
def goal(j):return (r(4,j)+prod(r(2,j),z(j)))%mod
M=goal(1);N=conj(M)
def coeff(i,j):return prod(r(i,j),inv((r(i)**j)%mod))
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
    remgcd(*p)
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
        check(len(T)-1=={11:45,13:54}[j])
        for _ in range(3):
            T=quotient(T,[-prod(Y,Y),N])
            T=quotient(T,[-prod(M,prod(Y,Y)),(M*N+Y*Y-E)%mod,-N])
        vals.append(T)
    remgcd(*vals)
    h=table(i,prod(prod(Y,Y),inv(N)))
    check(gcd(h[7],h[11])==[E])
    print('reduced resultants coprime, exceptional point checked')

def main():
    check(fmpz(prime).is_prime() and red(mod)==0)
    for j in [1]+chi:
        check((z(5*j)+r(2,j)*z(-3*j))%mod==r(4,j))
        check((z(6*j)+r(2,j)*C(2*j))%mod==prod(z(j),goal(j)))
    for i in (1,2,3):
        check(prod(coeff(i,7),M**7%mod)!=goal(7))
        for k in (1,2,3,4):
            if k!=i:check(coeff(i,7)!=coeff(k,7))
            check(coeff(i,7)!=64*coeff(k,7))
    p,q=2*E,D
    for j in range(2,8):p,q=q,(D*q-p)%mod
    check(q!=r(4,7))
    a=[]
    for j in (7,11):
        l=[E]
        for _ in range(j):l=mul(l,[M,-E])
        a.append(sub(add([O]*j+[E],l),[goal(j)]))
    remgcd(*a)
    for i in (1,2,3):triple(i)
    four(1)
    c=arb("2.618")
    bb,dd=val(B),val(D)
    check(2*bb-1<arb("2.4")<dd< c <1+bb)
    check(1+2*bb<2+dd and 1+2*bb<3+bb)
    check(dd/2<(1+bb)/2 and bb**2+(dd/2)**2-bb*dd*(arb.pi()/10).cos()<((3-bb)/2)**2)
    a=(2+c-bb-dd)/2
    check(0<2-a-bb<a)
    l=dd-c/2
    check(0<l<c/2 and bb**2+l*l-2*bb*l*(arb.pi()/10).cos()<(2-c/2)**2)
    check(1+bb>2*bb-1 and dd-bb<1)
    print("PASS")
if __name__=='__main__':main()
