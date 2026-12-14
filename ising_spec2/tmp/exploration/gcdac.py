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
    return add(scale(L,2),mul(Y,U)),add(sq(L),mul(U,add(mul(L,Y),mul(X,U))))
def resultant(i,s):
    t,q=power(3,s);T,Q=power(i,s)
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
def ask(i):
    p=resultant(i,7);q=resultant(i,11)
    print(i,len(p)-1,len(q)-1,flush=True)
    for tag,x in candidates():
        Q=[-prod(x,x),E]
        count=[0,0]
        for l,v in enumerate([p,q]):
            while not rem(v,Q):
                s=[]
                while len(v)>=len(Q):
                    s.insert(0,v[-1]);v=sub(v,[O]*(len(v)-len(Q))+scale(Q,v[-1]))
                    if len(s)+len(v)<len([p,q][l])-count[l]-1:break
                if l==0:p=s
                else:q=s
                v=s;count[l]+=1
        if min(count):print(tag, arb(val(x)).str(7),count,flush=True)
    print('left',len(p)-1,len(q)-1,'gcd...',flush=True)
    w=gcd(p,q)
    print('extra',len(w)-1,flush=True)
    if len(w)>1:
        import numpy as np
        print(np.roots([float(val(u)) for u in w[::-1]]))
for j in [1,2]:ask(j)


