"""Leading terms for the off-shell AAA branch. Exact over Q(zeta_60)."""
from af_known import (P, r, z, inv, mod, E, O, X, prod, add, sub, mul, scale, quotient,
                      rem, gcd, red, prime, det, check, interpolate, fmpz, remgcd, chi)
from math import comb
from itertools import combinations, permutations
from dd_eight import Syl, val, coeff, C3
import sympy as sp
from functools import lru_cache
A,B,C,G=[r(i) for i in (1,2,3,6)]
t,u,v,w,y=sp.symbols('t u v w y')
@lru_cache(None)
def power(n):
    Z=[t,-u,v,-w,y][:n]
    q=[sp.Integer(n)]
    for k in range(1,30):
        val=sum(Z[i-1]*q[k-i] for i in range(1,min(k,n+1)))
        if k<=n:val+=k*Z[k-1]
        q.append(sp.expand(val))
    return q

def five():
    f=power(5)
    h=[sp.expand(q.subs(t,0)) for q in f]
    check(h[7]==sp.expand(7*(v*u*u-v*w-u*y)))
    check(h[11].subs(u,0).expand()==sp.expand(11*v*(v*y+w*w)))
    check(h[13].subs({u:0,v:0}).expand()==13*w*w*y)
    check(h[11].subs({u:1,y:v*(1-w)}).expand()==sp.expand(-11*v*w*(v*v+w)))
    check(h[13].subs({u:1,y:v*(1-w)}).expand()==sp.expand(13*v*w*w*(v*v-w+1)))
    def mat(js,variables,values):
        return sp.Matrix([f[j]/j for j in js]).jacobian(variables).subs(values)
    T=mat([7,11,13,19],[t,u,v,w],{t:0,u:0,v:0,w:0,y:1})
    check(T.det()!=0)
    J=mat([7,11,13],[t,v,w],{t:0,u:1,w:0}).subs(y,v)
    check(sp.expand(J.det())==-v**5)
    for j in [7,11,13]:check(h[j].subs({u:1,w:0}).subs(y,v).expand()==0)
    check(sp.rem(h[17].subs({u:1,w:sp.Rational(1,2)}).subs(y,v/2),2*v*v+1,v)==17*v/16)
    print('A^5 PASS',flush=True)

def syl(u,v,m,n):
    check(len(u)<=m+1 and len(v)<=n+1)
    Q=[]
    for a,b,c in [(u,m,n),(v,n,m)]:
        for i in range(c):
            Q.append([O]*i+a+[O]*(m+n-i-len(a)))
    return det(Q)
def value(F,a):
    r=O
    for h in F[::-1]:r=prod(r,a)+h
    return r
def rank3():
    def fg(a):
        b,c=[E],[E];T={}
        for i in range(1,9):
            b,c=c,sub(scale(c,a),mul(b,X))
            if i>=3:T[i]=sub(c,[prod(r(6,2*i+1),inv(G))])
        return [syl(T[3],T[j],2,(j+1)//2) for j in (5,6,8)]
    H=[fg(i*E) for i in range(29)]
    F=[interpolate(list(U)) for U in zip(*H)]
    print('rank',list(len(z)-1 for z in F))
    remgcd(F[0],F[1])
    remgcd(F[0],F[2])
def aaa():
    q=power(3)
    F=[]
    for j in [7,11,13]:
        p=[O]*(j+1)
        for (a,b,c),d in sp.Poly(q[j],t,u,v).terms():
            p[b+c]+=int(d)*(B**(a+b)%mod)
        p[0]-=r(2,j)
        F=gcd(F,add(p,[]))
    print('AAA degree',len(F)-1)
    for j in [0,6,-6]:
        F=quotient(F,[-z(j),E])
    check(F==[E])

def poly(symbol):
    F={}
    for (a,b,c,d),h in sp.Poly(symbol,t,u,v,w).terms():
        F[b,c,d]=F.get((b,c,d),O)+int(h)*(G**a%mod)
    return F
def ev(q,a):
    m={}
    for (i,j,k),c in q.items():
        if k not in m:m[k]=[]
        m[k]=add(m[k],[O]*j+[prod(c,a**i%mod)])
    return m
def pw(p,n):
    f=[E]
    for i in range(n):f=mul(f,p)
    return f
def raw():
    F={}
    for j in [7,11,13,17]:
        F[j]=poly(power(4)[j]);F[j][0,0,0]-=r(6,j)
    return F
def eval4(F,a):
    L=ev(F[7],a)
    b=L[1];c=scale(L[0],-E)
    check(b[1]==-7*E)
    v0=prod(b[0],inv(7*E))
    R={};S={}
    for j in (11,13,17):
        Q=ev(F[j],a);f=[]
        for k,A in Q.items():
            f=add(f,mul(A,mul(pw(c,k),pw(b,j//4-k))))
        R[j]=f
        S[j]=[value(Q[k],v0) for k in range(j//4+1)]
    return R,v0,value(c,v0),S

def fourG():
    check(fmpz(prime).is_prime() and not red(mod))
    F=raw()
    J=[11,13,17]
    low=[eval4(F,k*E) for k in range(29)]
    base=interpolate([v[2] for v in low])
    check(len(base)==4 and base[0])
    def column(L):
        d=max(map(len,L))
        return [interpolate([q[k] if k<len(q) else O for q in L]) for k in range(d)]
    tab={j:column([a[0][j] for a in low]) for j in J}
    print('bidegrees',[(len(tab[j])-1,max(map(len,tab[j]))-1) for j in J],flush=True)
    for j,n,d in zip(J,(5,6,9),(7,9,12)):
        check(len(tab[j])==n+1 and max(map(len,tab[j]))==d+1)
    def res_at(k):
        T={j:[value(c,E*k) for c in tab[j]] for j in J}
        return [syl(T[11],T[j],5,len(T[j])-1) for j in J[1:]]
    Q=[res_at(k) for k in range(124)]
    U=[interpolate(list(v)) for v in zip(*Q)]
    check([len(v)-1 for v in U]==[40,59])
    # exceptional u=0
    Z=low[0][0]
    check(gcd(gcd(Z[11],Z[13]),Z[17])==[E])
    # at a common root of b and c
    exc=interpolate([syl(q[3][11],q[3][13],2,3) for q in low])
    remgcd(base,exc)
    vals=[]
    for L,a,c,S in low:
        cols=[]
        for j in (11,13):
            col=[]
            for k,b in enumerate(L[j]):
                col=add(col,scale(pw([a,E],k),b))
            cols.append(col)
        vals.append(cols)
    T={j:column([q[i] for q in vals]) for i,j in enumerate([11,13])}
    for j in [11,13]:
        for f in T[j][:j//4]:check(not rem(f,base))
    def subres(k):
        L=[[value(c,k*E) for c in T[j][j//4:]] for j in [11,13]]
        return syl(*L,3,3)
    remgcd(base,interpolate([subres(k) for k in range(67)]))
    for k in range(2):
        U[k]=quotient(U[k],X)
        for a in range(6):U[k]=quotient(U[k],base)
    for h in [(-11,1,3,5),(-7,-5,5,7),(-5,-3,-1,11)]:
        def sym(n):return sum((z(sum(f)) for f in combinations(h,n)),O)
        a,b,c=sym(2),sym(3),sym(4)
        check(sym(1)==G and value(base,a))
        for k in range(2):U[k]=quotient(U[k],[-a,E])
        L=eval4(F,a)[0]
        check(len(L[11])==6 and gcd(gcd(L[11],L[13]),L[17])==[-b,E])
        check(value(ev(F[7],a)[1],b))
        vals=(G,a,b,c)
        def e(Q):
            return sum((int(d)*prod(prod(vals[0]**i%mod,vals[1]**j%mod),prod(vals[2]**k%mod,vals[3]**l%mod)) for (i,j,k,l),d in sp.Poly(Q,t,u,v,w).terms()),O)
        check(all(e(power(4)[j])==r(6,j) for j in [7,11,13,17]))
        Q=[[e(sp.diff(power(4)[j],variable)) for variable in [t,u,v,w]] for j in [7,11,13,17,19]]
        found=[I for I in combinations(range(5),4) if det([Q[i][:] for i in I])]
        print('root',h,'first minor',found[0],flush=True)
        check(found[0]==(0,1,2,3))
    remgcd(*U)
    print('four A and G PASS')
def L(j):
    a=[2*E];b=[E]
    for k in range(2,j+1):a,b=b,sub(b,mul(X,a))
    return b
def table4(i,v,m):
    q={}
    for j in (7,11,13):
        q[j]=sub(L(j),[(coeff(i,j)*v**j+coeff(m,j)*(E-v)**j)%mod])
    return q
def find4(i,m):
    rows=[table4(i,k*E,m) for k in range(82)]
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
            q=table4(i,v,m)
            g=gcd(gcd(q[7],q[11]),q[13])
            if t==29:g=quotient(g,X)
            check(len(g)==2 and g[0]!=O)
            mat=[]
            for j in (7,11,13):
                mat.append([[a*b for a,b in enumerate(L(j))][1:],
                            [j*prod(coeff(i,j),v**(j-1)%mod)],
                            [j*prod(coeff(m,j),(E-v)**(j-1)%mod)]])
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

def target():
    check((z(16)+C3*z(-5)-B)%mod==O)
    for h in [(-12,0,12),(-16,4,6),(-6,-4,16)]:
        for j in [-1,1,*chi]:check(sum((z(i*j) for i in h),O)==r(2,j))
    W=prod(B-z(4),z(5))
    check(W==prod(B-z(-4),z(-5)))
    check(val(W)>val(B-E)>0 and val(W)<1)
    print('target PASS')

if __name__=='__main__':
    five()
    rank3()
    aaa()
    target()
    three()
    find4(1,3)
    find4(3,6)
    fourG()
    print('PASS')




