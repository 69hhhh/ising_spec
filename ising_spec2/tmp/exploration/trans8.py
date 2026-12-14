from dd_eight import *
def trip(i,k):
    # i,i,k
    Y=r(k);W=r(i)
    b=[M,-E];d=[(-Y*Y)%mod,M]
    a,c=[2*E],b
    L=[E];p=[]
    for j in range(2,14):
        a,c=c,sub(mul(c,mul(b,d) if j%2==0 else b),scale(mul(a,mul(b,X)),prod(W,W)))
        if j%2==0:L=mul(L,d)
        if j in (7,11,13):
            p.append(sub(scale(c,coeff(i,j)),mul(L,[r(8,j)]+[O]*(j-1)+[-coeff(k,j)])))
    g=gcd(gcd(*p[:2]),p[2])
    print('triple',i,k,len(g)-1,g if len(g)>1 else '')
    for u in range(60):
        v=prod(Y,z(u))
        from ward_pairs import rem
        if not rem(g,[-v,E]):print(u)
for i,k in [(2,1),(3,1),(2,2)]:trip(i,k)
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
    print('ABC',[len(a)-1 for a in p],gcd(*p))
abc()
