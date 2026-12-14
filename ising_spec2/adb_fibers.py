"""Local A,B,D fiber test.  Q(zeta_60) arithmetic, prime reduction for rank and gcd."""
from dd_eight import (P,r,z,mod,inv,check,sub,mul,scale,gcd,val,chi,add,
                      prod,quotient,O,E,X,interpolate,Syl,prime,red,remgcd,fmpz,
                      A,B,C3,D,F,G,H,M,coeff,pair,arb)
from math import comb
from itertools import permutations
from ward_pairs import rem
from flint import nmod_mat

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
        check(len(T)-1==(35 if j==11 else 42))
        vals.append(T)
    def remove_root(v,count):
        for k in range(count):
            for a in range(2):vals[a]=quotient(vals[a],[-v,E])
    remove_root(E,8 if i==1 else 1)
    for t in ((21,25,27) if i==1 else (21,23,27,29)):
        for w in (t,60-t):
            a=prod(r(i),z(w));v=prod(a,inv(a+D))
            remove_root(v,2 if i==2 and t==27 else 1)
            q=table4(i,v)
            g=gcd(gcd(q[7],q[11]),q[13])
            if i==2 and t==27:g=quotient(g,X)
            check(len(g)==2 and g[0]!=O)
            mat=[]
            for j in (7,11,13):
                mat.append([[a*b for a,b in enumerate(L(j))][1:],
                            [j*prod(coeff(i,j),v**(j-1)%mod)],
                            [j*prod(coeff(4,j),(E-v)**(j-1)%mod)]])
            det=[]
            for a,b,c in permutations(range(3)):
                det=add(det,scale(mul(mat[0][a],mul(mat[1][b],mat[2][c])),E if (b-a)%3==1 else -E))
            check(gcd(g,det)==[E])
    remgcd(*vals)
    print('AA',i,'D: leading determinants PASS')
def three():
    for i,k,points in [(1,4,[]),(2,4,[5,-5]),(1,2,[6,-6]),(1,1,[0,10,-10])]:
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
    for i in (1,2,4):
        for j in (1,2,4):
            if i==j:continue
            check(coeff(i,23)!=coeff(j,23))
            a,b,c=[prod(coeff(i,n),inv(coeff(j,n))) for n in (7,11,13)]
            check((b**3-a*c*c)%mod!=0)
    print('leading triples PASS')
def trip(i,k):
    Y=r(k);W=r(i)
    b=[M,-E];d=[(-Y*Y)%mod,M]
    a,c=[2*E],b
    lim=[E];p=[]
    for j in range(2,14):
        a,c=c,sub(mul(c,mul(b,d) if j%2==0 else b),scale(mul(a,mul(b,X)),prod(W,W)))
        if j%2==0:lim=mul(lim,d)
        if j in (7,11,13):
            p.append(sub(scale(c,coeff(i,j)),mul(lim,[r(8,j)]+[O]*(j-1)+[-coeff(k,j)])))
    g=gcd(gcd(*p[:2]),p[2])
    for u in {(2,1):[],(3,1):[0,4,-4],(2,2):[0,2,-2]}[i,k]:
        v=prod(Y,z(u))
        g=quotient(g,[-v,E])
    check(g==[E])
    print('three outputs',i,i,k,'PASS')
def abc():
    # v=C. x^2*d-((M-v)*d+(1-B^2)*v)*x+(M-v)*v =0
    b=[M,-E];d=[(-C3*C3)%mod,M]
    L=add(mul(b,d),scale(X,E-prod(B,B)));H=mul(b,X)
    q=[E];p=[]
    for j in range(1,12):
        q=mul(q,d)
        if j not in (7,11):continue
        c0,c1=[E],[]
        t0,t1=[E],[]
        for a in range(j):
            u,w=scale(mul(c1,H),-E),mul(c1,L)
            c0,c1=u,add(mul(c0,d),w)
            t0,t1=add(mul(t0,mul(b,d)),mul(t1,H)),sub(sub(mul(t1,mul(b,d)),mul(t0,d)),mul(t1,L))
        u=add(add(c0,scale(t0,coeff(2,j))),mul(q,[-r(8,j)]+[O]*(j-1)+[coeff(3,j)]))
        w=add(c1,scale(t1,coeff(2,j)))
        D0=add(mul(d,mul(u,u)),mul(w,add(mul(w,H),mul(u,L))))
        from ward_pairs import rem
        while not rem(D0,d):D0=quotient(D0,d)
        p.append(D0)

    check([len(a)-1 for a in p]==[21,33] and gcd(*p)==[E])
    v=prod(C3**2%mod,inv(M))
    a=prod(M-v,inv(E-B**2%mod))
    check((a**7+coeff(2,7)*(M-v-a)**7+coeff(3,7)*v**7-r(8,7))%mod!=0)
    print('ABC PASS')
def term(i,h,j):return prod(r(i,j),z(h*j))
def rank(X,Y,l):
    rows=[]
    for j in [-1,1,*chi]:
        d=[term(i,h,j) for i,h in X]
        e=[term(i,h,j) for i,h in Y]
        check(sum(d,O)%mod==sum(e,O)%mod==r(8,j))
        rows.append([red(v) for v in d+e])
    q=nmod_mat(rows,prime).rank()
    check(q==l)
    print(Y,'mod rank',q)
def main():
    check(fmpz(prime).is_prime() and red(mod)==0)
    for i in range(1,5):
        for k in range(i,5):
            if i!=4:pair(i,k)
    for i,k in [(2,1),(3,1),(2,2)]:trip(i,k)
    abc()
    inp=[(1,-6),(2,2),(4,1)]
    for y in [[(1,0),(3,3),(3,-3)],[(1,4),(3,1),(3,-3)],[(1,-4),(3,3),(3,-1)]]:
        rank(inp,y,5)
    rank(inp,[(2,0),(2,2),(2,-2)],4)
    rank(inp,[(4,1),(4,-1)],3)
    for a,b,c in [(inp[0],inp[1],(4,-1)),(inp[0],inp[2],(6,-1)),((2,0),(2,-2),(6,-1))]:
        check((term(*a,1)+term(*b,1)-term(*c,1))%mod==0)
    three()
    for i in (1,2):find4(i)
    L0=arb('4.989')
    check(3+val(C3)>L0 and 1+val(B+D)>L0 and 2*val(B)+val(C3)>L0)
    check(2+val(C3)+1>L0 and 2+val(D)<L0 and val(D)>2)
    check(1+val(B)<val(G) and 2*val(D)<L0 and val(B+G)<L0)
    print('PASS')
if __name__=='__main__':main()
