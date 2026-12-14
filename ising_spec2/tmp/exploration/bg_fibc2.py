"""Leading terms for a movable off-shell A leg.  Q(zeta_60) arithmetic, prime reduction for rank and gcd."""
from dd_eight import (P,r,z,mod,inv,check,sub,mul,scale,gcd,val,chi,add,
                      prod,quotient,O,E,X,interpolate,Syl,prime,red,remgcd,fmpz,
                      A,B,C3,D,F,G,H,M,coeff,pair,arb)
from math import comb
from itertools import permutations



def L(j):
    a=[2*E];b=[E]
    for k in range(2,j+1):a,b=b,sub(b,mul(X,a))
    return b
def table4(i,v):
    q={}
    for j in (7,11,13):
        q[j]=sub(L(j),[(coeff(i,j)*v**j+coeff(mm,j)*(E-v)**j)%mod])
    return q
def find4(i,m):
    global mm
    mm=m
    rows=[table4(i,k*E) for k in range(82)]
    vals=[]
    for j in [11,13]:
        n=3*j+(j//2)*7
        T=interpolate([Syl(h,j) for h in rows[:n+1]])
        check(len(T)-1==(35 if j==11 else 42))
        vals.append(T)
    def remove_root(v,count):
        for k in range(count):
            for a in range(2):vals[a]=quotient(vals[a],[-v,E])
    remove_root(E,8 if i==1 else 1)
    if i==1:remove_root(O,1)
    for t in ((19,21,29) if i==1 else (24,26,28)):
        for w in (t,60-t):
            a=prod(r(i),z(w));v=prod(a,inv(a+r(m)))
            remove_root(v,2 if t==29 else 1)
            q=table4(i,v)
            g=gcd(gcd(q[7],q[11]),q[13])
            if t==29:g=quotient(g,X)
            check(len(g)==2 and g[0]!=O)
            mat=[]
            for j in (7,11,13):
                mat.append([[a*b for a,b in enumerate(L(j))][1:],
                            [j*prod(coeff(i,j),v**(j-1)%mod)],
                            [j*prod(coeff(mm,j),(E-v)**(j-1)%mod)]])
            det=[]
            for a,b,c in permutations(range(3)):
                det=add(det,scale(mul(mat[0][a],mul(mat[1][b],mat[2][c])),E if (b-a)%3==1 else -E))
            check(gcd(g,det)==[E])
    remgcd(*vals)
    print('AA',i,m,'leading determinants PASS')
def three():
    for i,k,points in [(1,6,[]),(3,6,[]),(1,3,[1,-1])]:
        f=[]
        for j in (7,11,13):
            q=scale([(-1)**l*comb(j,l)*E for l in range(j+1)],coeff(i,j))
            f=gcd(f,add(q,[-coeff(k,j)]+[O]*(j-1)+[E]))
        if k==1:f=quotient(f,X)
        for t in points:
            v=prod(z(t),inv(r(k)))
            f=quotient(f,[-v,E])
            if t==0:continue
            def u(j):return (v**(j-1))%mod
            def w(j):return (coeff(i,j)*(E-v)**(j-1))%mod
            for a,b in [(17,19),(11,13),(7,11)]:
                check(prod(u(a),w(b))!=prod(u(b),w(a)))
            for j in [1]+chi:check((v**j+coeff(i,j)*(E-v)**j-coeff(k,j))%mod==0)
            check((inv(v)+r(i)**2*inv(E-v)-r(k)**2)%mod==0)
        check(f==[E])
    for i in (1,3,6):
        for j in (1,3,6):
            if i==j:continue
            check(coeff(i,23)!=coeff(j,23))
            a,b,c=[prod(coeff(i,n),inv(coeff(j,n))) for n in (7,11,13)]
            check((b**3-a*c*c)%mod!=0)
    print('leading triples PASS')


three();find4(1,3);find4(3,6)
