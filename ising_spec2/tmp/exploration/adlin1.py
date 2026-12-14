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
def resultant(i,s):
    t,q=power(4,s);T,Q=power(i,s)
    a=sub(t,T);b=sub(Q,q)
    return add(sq(b),mul(a,add(mul(b,t),mul(a,q))))
def prod(a,b):return (a*b)%mod
def candidates():
    for i in range(9):
        for j in range(i+1):
            if i==0:yield '0',O
            elif not j:yield str(i),r(i)
            else:
                yield f'{i}+{j}',r(i)+r(j)
                if i!=j:yield f'{i}-{j}',r(i)-r(j)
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
G=[]
for tags in combinations(chi[:4],3):
    L=linear(tags)
    G=gcd(G,L)
    print(tags,len(L)-1,len(G)-1)
    print('gcd roots')
    l=G
    for name,x in list(candidates())+[('right',None),('2s',None)]:
        Q=[-prod(x,x),E] if x is not None else ([-E-prod(r(4),r(4)),E] if name=='right' else [-2*E,E])
        i=0
        while l and not rem(l,Q):l=quotient(l,Q);i+=1
        if i:print(name,i)
    print('extra',len(l)-1)
    if len(l)>1:
        import numpy as np
        print(np.roots([float(val(u)) for u in l[::-1]]))

