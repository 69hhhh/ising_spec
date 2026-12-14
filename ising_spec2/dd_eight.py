"""Local DD -> eighth mass. Exact algebra over Q(zeta_60), gaps in Arb."""
from af_known import (P,r,z,mod,inv,check,sub,mul,scale,gcd,val,chi,add,
                      prod,quotient,O,E,X,interpolate,Syl,prime,red,remgcd,fmpz)
from ward_pairs import C,arb
A,B,C3,D,F,G,H,M=[r(i) for i in range(1,9)]

def coeff(i,j):return prod(r(i,j),inv((r(i)**j)%mod))
def pair(i,k):
    u,v=r(i),r(k)
    a=[(u*u)%mod];b=[(-(M*M+u*u-v*v)*inv(M))%mod]
    q=a+b+[E]
    out=[]
    for j in (7,11):
        P1=P2=[E]
        for _ in range(j):
            P1=mul(P1,X);P2=mul(P2,[M,-E])
        f=sub(add(scale(P1,coeff(i,j)),scale(P2,coeff(k,j))),[r(8,j)])
        out.append(len(gcd(q,f))-1)
    print('pair',i,k,out)
    check(0 in out)
def triple(i):
    Y=r(i)
    b=[M,-E];d=[(-Y*Y)%mod,M]
    a,c=[2*E],b
    L=[E];p=[]
    for j in range(2,12):
        a,c=c,sub(mul(c,mul(b,d) if j%2==0 else b),mul(a,mul(b,X)))
        if j%2==0:L=mul(L,d)
        if j in (7,11):
            p.append(sub(c,mul(L,[r(8,j)]+[O]*(j-1)+[-coeff(i,j)])))
    deg=tuple(len(q)-1 for q in p)
    check(deg==((9,15) if i==1 else (10,16)) and gcd(*p)==[E])
    print('triple AA',i,deg)
def table(i,v):
    b=M-v
    d=[O,(M*v-r(i)**2)%mod]
    t=[O,v];R={}
    a=[[3*E],[b],sub([prod(b,b)],scale(d,2*E))]
    for j in range(3,14):
        a.append(add(sub(scale(a[-1],b),mul(d,a[-2])),mul(t,a[-3])))
        if j in (7,11,13):
            R[j]=add(a[-1],[(coeff(i,j)*v**j-r(8,j))%mod])
    return R
def four(i):
    Y=r(i)
    rows=[table(i,k*E) for k in range(82)]
    vals=[]
    for j in [11,13]:
        n=3*j+(j//2)*7
        T=interpolate([Syl(h,j) for h in rows[:n+1]])
        print('AAAY',i,'eliminate with',j,'degree',len(T)-1)
        check(len(T)-1=={1:{11:45,13:54},2:{11:52,13:62}}[i][j])
        for _ in range(3):
            T=quotient(T,[-prod(Y,Y),M])
            T=quotient(T,[-prod(M,prod(Y,Y)),(M*M+Y*Y-E)%mod,-M])
        vals.append(T)
    remgcd(*vals)
    h=table(i,prod(prod(Y,Y),inv(M)))
    check(gcd(h[7],h[11])==[E])
    print('reduced resultants coprime, exceptional point checked')
def gaps():
    c=arb('2.618');d=arb('2.98');L=arb('3.40');h1=arb('5.235')
    k=val(D)*(arb.pi()/30).sin()
    check(1+val(B)>c and 1+val(C3)>d and 2*val(B)<L<1+val(D))
    check(val(B+C3)>L and val(M)<2*val(D)<arb('4.81'))
    check(1+2*val(C3)>2*val(D) and 3*val(B)>2*val(D))
    check(arb('4.72')+2*k<2*c and k<arb('.252') and val(M)<arb('4.784'))
    for m in [arb('4.72'),val(M)]:
        slope=arb('1.001')*2*k/(2*c-m)
        check(slope<arb('1.112'))
        for h in [L,h1]:
            u=k+(m-h)*slope/2
            R=(c-h/2)*(d-h/2)-u*u
            V=(c-h/2)**2-u*u
            t=(h/2)**2+u*u
            print(m.str(7),h.str(7),'R,V,t',R.str(8),V.str(8),t.str(10))
            check(R>arb('.00018') and t<c*c)
            if h>5 or m<arb('4.73'):check(V>arb('.00000015'))
    # Coarse short-time lower bounds. s=|r_x|/|r|, u=T/|r|.
    check(c-arb('4.784')/2-arb('.252')*arb('.8')>arb('.02'))
    check(c-L/2+L*(arb('.556')**2+arb('.4')**2).sqrt()-arb('4.784')*arb('.556')-arb('.252')>arb('.15'))
def main():
    check(fmpz(prime).is_prime() and red(mod)==0)
    for j in [1]+chi:check(prod(r(4,j),C(j))==r(8,j))
    for i in range(1,5):check(prod(coeff(i,7),M**7%mod)!=r(8,7))
    for i in range(1,4):check(coeff(i,7)!=coeff(4,7))
    for i,k in [(1,1),(1,2),(1,3),(2,2)]:pair(i,k)
    for i in (1,2):
        q=[]
        for j in (7,11):
            a=[E]
            for _ in range(j):a=mul(a,[M,-E])
            q.append(sub(add([O]*j+[E],scale(a,coeff(i,j))),[r(8,j)]))
        check(gcd(*q)==[E])
    for i in (1,2,4):
        for u in (1,2,4):
            check(coeff(i,7)!=64*coeff(u,7))
            if i!=u:check(coeff(i,7)!=coeff(u,7))
    for i in range(1,5):triple(i)
    for i in [1,2]:four(i)
    gaps()
    print('PASS')
if __name__=='__main__':main()

