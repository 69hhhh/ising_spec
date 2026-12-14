"""Exact pair and triple obstructions for AF against A,B,C-only channels.
All polynomial operations in the main proof are over Q(zeta_60).
"""
from ward_pairs import P,r,z,mod,inv,check,sub,mul,scale,gcd,rem,val,chi
from ad_linear import sq,add,prod,quotient,O,E,X
from collections import Counter
from flint import fmpq, fmpz, nmod_poly
from functools import lru_cache
F=r(5)

def powerpair(i,k,j):
    a=[(r(i)**2-r(k)**2)%mod,E]
    b=scale(X,r(i)**2%mod)
    def po(v,w):
        c,d=[E],[]
        for _ in range(j):
            wd=scale(d,w)
            c,d=sub(mul(c,v),mul(b,wd)),add(add(mul(d,v),scale(c,w)),mul(a,wd))
        return c,d
    c,d=po([],E);f,g=po(X,-E)
    U=r(i,j)*inv(r(i)**j%mod)%mod
    V=r(k,j)*inv(r(k)**j%mod)%mod
    c=add(scale(c,U),scale(f,V))
    d=add(scale(d,U),scale(g,V))
    return add(scale(c,2*E),mul(a,d)),add(sq(c),mul(d,add(mul(a,c),mul(b,d))))

def double(i,k,j):
    t,q=powerpair(1,5,j)
    a,b=powerpair(i,k,j)
    a,b=sub(t,a),sub(b,q)
    return add(sq(b),mul(a,add(mul(b,t),mul(a,q))))

def pairs():
    roots={(1,1):[8,30,28,28],(1,2):[7,20,22,22,28,28],
           (1,3):[7,18,24,22,22],(2,2):[8,14,14,22,22],
           (2,3):[7,10,18,14,14,28,28]}
    for ik,rr in roots.items():
        G=[]
        for j in [7,11]:
            q=double(*ik,j)
            for _ in range(rr[0]):q=quotient(q,X)
            for h in rr[1:]:
                s=(E+F**2+F*(z(h)+z(-h)))%mod
                for _ in range(2):q=quotient(q,[-s,E])
            G.append(q)
        check(gcd(*G)==[E])
        print('pair',ik,'s power',rr[0],'angle multiplicities',{h:n*2 for h,n in Counter(rr[1:]).items()},flush=True)

def cube(i,v):
    Y=r(i)
    a=F-v;b=[O,(F*v-Y*Y)%mod];d=[O,v]
    H={}
    l=[[3*E],[a],sub([prod(a,a)],scale(b,2*E))]
    for j in range(3,14):
        l.append(add(sub(scale(l[-1],a),mul(b,l[-2])),mul(d,l[-3])))
        if j in (7,11,13):H[j]=add(l[j],[(r(i,j)*powmod(v*inv(Y%mod)%mod,j)-r(5,j))%mod])
    return H
def powmod(v,j):return (v**j)%mod

def det(a):
    # field elimination on small matrices
    val=E
    for i in range(len(a)):
        k=next((k for k in range(i,len(a)) if a[k][i]),None)
        if k==None:return O
        if k!=i:a[i],a[k]=a[k],a[i];val=-val
        di=a[i][i]
        val=prod(val,di)
        u=inv(di)
        for t in range(i+1,len(a)):
            if not a[t][i]:continue
            v=prod(a[t][i],u)
            for k in range(i+1,len(a)):
                a[t][k]-=prod(v,a[i][k])
    return val

def Syl(H,j):
    k=j//2
    M=[]
    for n,l,d in [(7,k,3),(j,3,k)]:
        a=H[n]+[O]*(d+1-len(H[n]))
        check(len(a)==d+1)
        for w in range(l):M.append([O]*w+a+[O]*(l-1-w))
    return det(M)
def interpolate(values):
    out=[];b=[E];k=0
    while values:
        out=add(out,scale(b,values[0]))
        values=[y-x for x,y in zip(values,values[1:])]
        b=scale(mul(b,[-k*E,E]),P([fmpq(1,k+1)]))
        k+=1
    return out

prime=1000081;root=860013
def red(q):
    v=0
    for a in q.coeffs()[::-1]:v=(v*root+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
    return v
def remgcd(g,h):
    # ensure a common positive-degree divisor cannot disappear modulo the prime
    u,v=[nmod_poly([red(a) for a in f],prime) for f in (g,h)]
    check(u.degree()==len(g)-1 and v.degree()==len(h)-1)
    check(u.gcd(v).degree()==0)
def candidates(i):
    angles=([0,2,-2,8,-8]*2+[6,-6,10,-10,12,-12] if i==1 else
           [0,2,-2,6,-6]*2+[8,-8,10,-10,12,-12]+[4,-4]*3)
    return angles

def triple(i):
    Y=r(i)
    H=[cube(i,k*E) for k in range(3*13+6*7+1)]
    A=[]
    for j in [11,13]:
        D=3*j+(j//2)*7
        Q=interpolate([Syl(h,j) for h in H[:D+1]])
        print('AAY',i,'resultant 7',j,'degree',len(Q)-1,flush=True)
        for v in candidates(i):
            Q=quotient(Q,[-prod(Y,z(v)),E])
        for l in range(3):
            Q=quotient(Q,[-prod(Y,Y),F])
            Q=quotient(Q,[-prod(F,prod(Y,Y)),(F*F+Y*Y-E)%mod,-F])
        A.append(Q)
    remgcd(*A)
    print('coprime remainders',i,flush=True)

if __name__=='__main__':
    check(fmpz(prime).is_prime() and red(mod)==0)
    pairs()
    for i in (1,2):triple(i)

def actual(i):
    Y=r(i)
    h=cube(i,prod(prod(Y,Y),inv(F)))
    check(gcd(h[7],h[11])==[E])
    check(val(r(5,11))<0 and val(r(i,11))>0 and val(F)>1+val(Y))
    count=0
    for j,n in sorted(Counter(candidates(i)).items()):
        v=prod(Y,z(j))
        h=cube(i,v)
        G=gcd(gcd(h[7],h[11]),h[13])
        check(len(G)==n+1)
        for k in range(60):
            t=prod(z(k),inv(Y))
            if rem(G,[-t,E]):continue
            G=quotient(G,[-t,E])
            c=[-prod(v,t),prod((F*v-Y*Y)%mod,t),v-F,E]
            for l in range(60):
                while len(c)>1 and not rem(c,[-z(l),E]):
                    c=quotient(c,[-z(l),E])
            check(c==[E])
            count+=1
        check(G==[E])
    print('AAY',i,'all',count,'remaining triples lie on unit circle')
if __name__=='__main__':
    for i in (1,2):actual(i)

def escape():
    from math import comb
    for i in (1,2):
        G=[]
        for j in (7,11):
            b=prod(r(i,j),inv(powmod(r(i),j)))
            H=sub([r(5,j)]+[O]*(j-1)+[E],[(b*comb(j,k)*powmod(F,j-k))%mod for k in range(j+1)])
            G=gcd(G,H)
        check(G==[E])
        print('vanishing components, surviving mass index',i,'gcd=1')

if __name__=='__main__':escape()
