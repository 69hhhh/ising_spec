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
for i in (1,2):
 a=gcd(resultant(i,7),resultant(i,11))
 for s in [13,17,19]:
    a=gcd(a,resultant(i,s))
    print(i,s,len(a)-1,flush=True)
 b=mul(X,X)
 T=[E]
 for tag,x in candidates():
    Q=[-prod(x,x),E]
    if not rem(a,Q): T=mul(T,[O,E] if tag=='0' else sq(sq(Q)))
 T=[O]*(len(a)-len(T)-(4 if i==2 else 0))+T
 if i==2:T=mul(T,sq(mul([-2*E,E],[-E-prod(r(4),r(4)),E])))
 print('verified?',a==T, [str(x)[:15] for x in a[:3]])

