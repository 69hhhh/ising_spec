"""Two exact linear annihilators of AA and AB on the AD triangle."""
from ward_pairs import *
O=P([]);E=P([1]);X=[O,E]
def add(a,b):return sub(a,scale(b,-1))
def sq(a):return mul(a,a)
def power(i,s):
    Y=[(E-r(i)**2)%mod,E]
    def times(p,q):
        a,b=p;c,d=q
        bd=mul(b,d)
        return sub(mul(a,c),mul(bd,X)),add(add(mul(a,d),mul(b,c)),mul(bd,Y))
    def exp(p,n):
        a=([E],[])
        for _ in range(n):a=times(a,p)
        return a
    A=exp(([],[E]),s);H=exp((X,[-E]),s)
    L,U=[add(x,scale(y,(r(i,s)*inv(r(i)**s%mod))%mod)) for x,y in zip(A,H)]
    return L,U
def prod(a,b):return (a*b)%mod
def quotient(p,q):
    q0=inv(q[-1]);a=[O]*(len(p)-len(q)+1)
    while len(p)>=len(q):
        v=(p[-1]*q0)%mod
        a[len(p)-len(q)]=v
        p=sub(p,[O]*(len(p)-len(q))+scale(q,v))
    check(not p)
    return a
def dot(u,v):
    g=[]
    for x,y in zip(u,v):g=add(g,mul(x,y))
    return g
def cross(u,v):
    return [sub(mul(u[i-2],v[i-1]),mul(u[i-1],v[i-2])) for i in range(3)]
def linear(cols):
    u,v=zip(*(power(2,s) for s in cols))
    A,w=zip(*(power(1,s) for s in cols))
    check(not any(w))
    C=cross([sub(x,y) for x,y in zip(u,A)],v)
    J=gcd(*C[:2]);J=gcd(J,C[2])
    C=[quotient(z,J) for z in C]
    t,q=zip(*(power(4,s) for s in cols))
    V=dot(C,[sub(x,y) for x,y in zip(t,A)])
    W=dot(C,q)
    return add(sq(V),mul(W,add(mul(V,[E-prod(r(4),r(4)),E]),mul(X,W))))
def audit():
    G=[]
    for tags in [(7,11,13),(7,11,17)]:
        L=linear(tags)
        G=gcd(G,L)
        print(tags,'degree',len(L)-1,'running gcd',len(G)-1)
    T=[O]*9+[E]
    for y in [r(2),r(3),r(4),r(7)-r(4)]:
        T=mul(T,sq([-prod(y,y),E]))
    T=mul(T,sq(mul([-2*E,E],[-E-prod(r(4),r(4)),E])))
    check(G==T)
    print('gcd = t^9 times all six squared factors.')
    check(val(r(2))<arb('1.7') and val(r(7)-r(4))<arb('1.7'))
    check(arb('1.7')<val(r(3))<val(r(4))<val(E+prod(r(4),r(4))).sqrt()<arb('2.753'))
    check(arb('2.753')<val(r(5))<val(r(6))<arb('3.25'))
    print('PASS: 3 possible common zeros on [1.7,3.25], none at r5 or r6.')
if __name__=='__main__':audit()

