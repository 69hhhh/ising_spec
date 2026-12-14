"""Univariate and bivariate exact elimination in Z[zeta60]."""
from functools import lru_cache
from time import perf_counter
from flint import fmpz_mpoly_ctx as CT
from ward_pairs import check,r,z,mod,inv,chi,conj
from af_known import prime,root,red
K=CT.get(('v','t','w','e'))
v,t,w,e=K.gens()
def co(x):check(all(a.denominator==1 for a in x.coeffs()));return K.from_dict({(0,0,0,i):int(a) for i,a in enumerate(x.coeffs()) if a})
phi=co(mod)
def y(i,j):return co(r(i,j))
def rc(i,j):return co((r(i,j)*inv((r(i)**j)%mod))%mod)
def base(k):
    L=y(6,1)+y(2,1)*w-v
    d=(w*y(6,1)+y(2,1))*v-w*y(k,1)**2
    return L,d%phi
def goal(j):return y(2,j)*w**j+y(6,j)
def four(k,upto=17):
    L,d=base(k)
    ts=v*t*w
    a=[3+v*0,L,(L*L-2*t*d)%phi]
    f={}
    for j in range(3,upto+1):
        a.append((L*a[-1]-t*d*a[-2]+ts*a[-3])%phi)
        if j in chi:f[j]=a[-1]+rc(k,j)*v**j-goal(j)
    return f

def ct(f):
    a=[{} for i in range(f.degrees()[1]+1)]
    for (i,j,k,l),q in f.to_dict().items():a[j][i,0,k,l]=q
    return [K.from_dict(g) for g in a]
def det(a,b):
    m,n=len(a)-1,len(b)-1
    # subset DP skipping all zero products
    @lru_cache(None)
    def go(U):
        s=U.bit_count()
        if not s:return 1+0*v
        i=m+n-s
        A=a if i<n else b
        sh=i if i<n else i-n
        sign=1
        z=0*v
        for k in range(m+n):
            if U>>k&1:
                if sh<=k<sh+len(A) and A[k-sh]:
                    z+=sign*A[k-sh]*go(U^(1<<k))
                sign=-sign
        return z%phi
    ans=go((1<<(m+n))-1)

    go.cache_clear()
    return ans
from ward_pairs import P
def dic(f):
    q={}
    for (i,j,k,l),x in f.to_dict().items():
        check(j==0)
        if (i,k) not in q:q[i,k]=[0]*16
        q[i,k][l]=x
    return {t:P(c) for t,c in q.items()}
def dquo(f,g):
    f=f.copy()
    a,b=max(g)
    d=inv(g[a,b]);res={}
    for i in range(max(k[0] for k in f),a-1,-1):
        while True:
            V=[k for (j,k),u in f.items() if i==j and u]
            if not V:break
            for k in sorted(V,reverse=True):
                if not f[i,k]:continue
                x,y=i-a,k-b
                check(y>=0)
                s=res[x,y]=(f[i,k]*d)%mod
                for (l,r0),z0 in g.items():
                    key=x+l,y+r0
                    f[key]=f.get(key,P([]))-(s*z0)%mod
                    check(key<=(i,k))
    check(not any(f.values()))
    return res
def generate(k):

    f=four(k)
    L,d=base(k)
    D=dic(d)
    Q=dic((L*d-v*w)%phi)
    s=perf_counter()
    Q0=[]
    for j,n in [(11,3),(13,4),(17,5)]:
        q=dic(det(ct(f[7]),ct(f[j])))
        for i in range(n):q=dquo(q,D)
        for i in range(3):q=dquo(q,Q)
        print('done',k,j,len(q),perf_counter()-s,flush=True)
        Q0.append(q)
    return Q0

from af_known import E,O,prime,root,remgcd,powerpair,sub,mul,add,sq,quotient,fmpz
from ward_pairs import C
from flint import nmod_poly as NP,nmod_mpoly_ctx as NCT,fq_default_ctx,fq_default_poly_ctx
from math import comb
from itertools import combinations_with_replacement
B,G=r(2),r(6)
def pair(i,k,j):
    t,q=powerpair(2,6,j)
    a,b=powerpair(i,k,j)
    a,b=sub(t,a),sub(b,q)
    return add(sq(b),mul(a,add(mul(b,t),mul(a,q))))
def S(h):return (B**2+G**2+B*G*C(h))%mod
def pairs():
    for i,k in combinations_with_replacement([1,2,3,4],2):
        D=[pair(i,k,j) for j in [7,11]]
        q={}
        for h in [-1]+list(range(31)):
            x=O if h<0 else S(h)
            while all(not sum((v*x**j for j,v in enumerate(f)),O)%mod for f in D):
                D=[quotient(f,[-x,E]) for f in D]
                q[h]=q.get(h,0)+1
        remgcd(*D)
        print('pair',i,k,q,flush=True)
def tri(i,k):
    L,d=base(k)
    A,B=2+0*v,L
    f=[]
    for j in range(2,14):
        A,B=B,(B*L*(d if j%2==0 else 1)-A*L*w*v*y(i,1)**2)%phi
        if j in chi:f.append(dic((B*rc(i,j)+d**(j//2)*(rc(k,j)*v**j-goal(j)))%phi))
    return f
def abc():
    a,d=base(3)
    L=(a*d+(1-y(2,1)**2)*w*v)%phi;H=a*v*w
    c0,t0,c1,t1=1,1,0,0
    f=[]
    for j in range(1,14):
        c0,c1=(-c1*H)%phi,(d*c0+c1*L)%phi
        t0,t1=(t0*a*d+t1*H)%phi,(t1*a*d-t0*d-t1*L)%phi
        if j in chi:
            u,q=(c0+t0*rc(2,j)+d**j*(rc(3,j)*v**j-goal(j)))%phi,(c1+t1*rc(2,j))%phi
            D=dic((d*u*u+q*(q*H+u*L))%phi)
            for _ in range(j+1):D=dquo(D,dic(d))
            f.append(D)
    return f

def exact(n):
    if n[0]=='4':return generate(1 if n=='4A' else 2)
    if n=='ABC':return abc()
    return tri(1 if n[0]=='A' else 2,1+'ABCD'.index(n[2]))

# Ring K[u]/(u^2-Au+B), split algebras allowed. Each exact zero is
# checked in the entire ring, not just after reduction.
class Q:
    def __init__(self,a=O,b=O):
        if isinstance(a,Q):self.a,self.b=a.a,a.b
        else:self.a,self.b=(E*a if isinstance(a,int) else a),b
    def __add__(self,x):
        if not isinstance(x,Q):x=Q(x)
        return Q(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __mul__(self,x):
        if isinstance(x,int):return Q(x*self.a,x*self.b)
        if not isinstance(x,Q):x=Q(x)
        if not self.b and not x.b:return Q((self.a*x.a)%mod)
        if not self.b or not x.b:return Q((self.a*x.a)%mod,(self.a*x.b+self.b*x.a)%mod)
        t=self.b*x.b%mod
        return Q((self.a*x.a-Q.B*t)%mod,(self.a*x.b+self.b*x.a+Q.A*t)%mod)
    __rmul__=__mul__
    def __neg__(self):return Q(-self.a,-self.b)
    def __sub__(self,t):return self+-t
    def __bool__(self):return bool(self.a) or bool(self.b)
    def __pow__(self,j):
        if j==0:return Q(E)
        if j==1:return self
        q=self**(j//2)
        return q*q if j%2==0 else q*q*self
    def rd(self):return (red(self.a)+Q.value*red(self.b))%prime
    @staticmethod
    def root(A,B,k):
        Q.A,Q.B,Q.value=A%mod,B%mod,k
        check((k*k-red(Q.A)*k+red(Q.B))%prime==0 and (2*k-red(Q.A))%prime!=0)
        return Q(O,E)
Q.value=0
def power(a,degree):
    p=[Q(E)]
    for j in range(degree):p.append(p[-1]*a)
    return p
def deg(f,i=0):return max(j[i] for j in f)
def rev(f,i):
    n=deg(f,i)
    return {((a,n-b) if i else (n-a,b)):x for (a,b),x in f.items()}
def shift(f,c,i,order):
    # Keep total degrees strictly below order only after both translations
    n=deg(f,i)
    V=power(c,n)
    out={}
    for (a,b),x in f.items():
        u=(a,b)[i]
        end=order if i==1 else order-b
        for k in (range(min(u+1,end)) if c else ([u] if u<end else [])):
            key=(a,k) if i else (k,b)
            q=V[u-k]*x
            if k!=0 and k!=u:q=q*comb(u,k)
            out[key]=out.get(key,Q())+q
    return {k:t for k,t in out.items() if t}
def mshift(f,x,y,u):
    # translate w first then v
    d=shift(f,x,1,u)
    return shift(d,y,0,u) if d else {}
def ns(h):
    return {a:red(b) for a,b in h.items() if red(b)}
def checkcontent(f,x):
    p=power(x,deg(f,1))
    a={}
    for (i,j),c in f.items():
        a[i]=a.get(i,Q())+p[j]*c
    check(not any(a.values()))
    q={}
    for i in range(deg(f)+1):
        a=O
        for j in range(deg(f,1),0,-1):
            a=(a*x.a+f.get((i,j),O))%mod
            if a:q[i,j-1]=a
    return q
def field(f,k):
    u=[0]*(deg(f)+1)
    p=[pow(k,j,prime) for j in range(deg(f,1)+1)]
    for (i,j),v in f.items():u[i]=(u[i]+v*p[j])%prime
    return NP(u,prime)
def tangent(f):
    m=min(i+j for (i,j) in f)
    d=[0]*(m+1)
    for (i,j),x in f.items():
        if i+j==m:d[i]=x
    return m,NP(d,prime)
def common(g):
    p=g[0].gcd(g[1]).gcd(g[2])
    roots=p.roots()
    check(sum(n for x,n in roots)==p.degree())
    return [int(x) for x,n in roots]
def blow(h,m,slope):
    # input exact or modular, choose chart; exceptional divisor is new w=0.
    return {(i if slope!='I' else j,i+j-m):x for (i,j),x in h.items()}
def pull(h,m,a):
    V=[1]
    for i in range(m):V.append(V[-1]*a%prime)
    f={}
    for (i,j),x in h.items():
        for k in (range(i+1) if a else [i]):
            f[k,j]=(f.get((k,j),0)+x*comb(i,k)*V[i-k])%prime
    return {k:x for k,x in f.items() if x}
def tree(F,depth=0):
    check(depth<32)
    m,p=zip(*(tangent(f) for f in F))
    check(min(m)>0)
    st=[]
    for y0 in common(p)+(['I'] if all(q.degree()<h for q,h in zip(p,m)) else []):
        child=[]
        for f,h in zip(F,m):
            g=blow(f,h,y0)
            child.append(pull(g,deg(g),y0) if y0 and y0!='I' else g)
        st.append((y0,tree(child,depth+1)))
    return m,st
def order(T):
    m,st=T
    return [i+max([order(U)[a] for k,U in st]+[0]) for a,i in enumerate(m)]
def el(s):
    return Q((s%mod))
def tangent_lift(n,i,h,y0,s,x,y):
    if s==0 or s=='I':return Q()
    Y=r(i)
    if h=='I':
        for k in range(60):
            a=Q(inv((Y*z(k))%mod))
            if a.rd()==s:return a
    if h=='Y':
        a=Q(B*inv((Y*Y)%mod)%mod)*y**2*(Q(Q.A)-x)**2
        check(a.rd()==s)
        return a
    if h=='Z':a=el(Y**2*inv(B))
    elif h in (29,31):a=Q(B)
    else:raise ArithmeticError((n,i,h,y0,s))
    check(a.rd()==s)
    return a

def certify(F,T,n,i,h,y0,x,y,d=0):
    m,st=T
    for g,l in zip(F,m):
        check(all(a+b>=l for (a,b) in g))
    for s,U in st:
        value=tangent_lift(n,i,h,y0,s,x,y)
        nxt=[]
        for f,l,u in zip(F,m,order(U)):
            g=blow(f,l,s)
            if g:g=shift(g,value,0,u)
            nxt.append(g)
        certify(nxt,U,n,i,h,y0,x,y,d+1)

def rootspecial(n,i,h,k,y0):
    Y=r(i)
    if h=='Y':
        X=E if n[0]=='4' else Y
        x=Q.root((X**2-B**2-G**2)*inv(G*B%mod),E,k)
        y=Q(G)+x*B if y0!='I' else Q()
    else:
        x=({'Z':Q(),'I':Q(),'W':el(-B*inv(G))}.get(h) if isinstance(h,str) else Q(z(h)))
        y=Q()
        if y0!='I' and y0:
            if h=='I':
                b=el(Y**2*inv(G))
                if b.rd()==y0:y=b
                else:
                    X=B if n=='BBA' else E
                    y=Q.root((G**2+Y**2-X**2)*inv(G),Y**2,y0)
            else:
                for m in range(60):
                    a=el(Y*z(m))
                    if a.rd()==y0:y=a;break
    check(x.rd()==(0 if h=='I' else k))
    check(y.rd()==(0 if y0=='I' else y0))
    return x,y

def report(n,F):
    i=1 if n in ('4A','BBA') else (2 if n=='4B' else 'ABCD'.index(n[-1])+1)
    Y=E if n[0]=='4' else r(i)
    pol=NP([red(G*B%mod),red((G**2+B**2-Y**2)%mod),red(G*B%mod)],prime)
    opts=[(h,pow(root,h,prime)) for h in range(1,60,2)]
    opts+=[('Z',0),('I',0),('W',red(-B*inv(G)%mod))]
    if n in ('AAA','AAD','BBA','4A','4B'):
        check(len(pol.roots())==2)
        opts += [('Y',int(x)) for x,l in pol.roots()]
    for h,k in opts:
        P=[rev(p,1) for p in F] if h=='I' else F
        if n=='4A' and h in (25,29,31,35):P=[checkcontent(f,Q(z(h))) for f in P]
        ff=[ns(f) for f in P]
        U=[field(f,k) for f in ff]
        check(all(U))
        ys=common(U)+(['I'] if all(f.degree()<deg(g) for g,f in zip(P,U)) else [])
        if not ys:continue
        m0=0
        for a in ys:
            x,y=rootspecial(n,i,h,k,a)
            Q0=[rev(f,0) for f in P] if a=='I' else P
            g=[ns(f) for f in Q0]
            H=[{(j,l):int(q) for (j,_,l),q in Kp.from_dict({(u,0,v):c for (u,v),c in f.items()}).compose(vp+y.rd(),tp,wp+x.rd()).to_dict().items()} for f in g]
            T=tree(H)
            L=order(T)
            m0=max(m0,max(L))
            F0=[mshift(f,x,y,l) for f,l in zip(Q0,L)]
            certify(F0,T,n,i,h,a,x,y)
        print(n,h,len(ys),m0,flush=True)
Kp=NCT.get(('v','t','z'),prime)
vp,tp,wp=Kp.gens()


from flint import fmpz_mod_poly_ctx
def modpol(f):
    return Kp.from_dict({(a,0,b):red(c) for (a,b),c in f.items()})
def modthree(f):
    x={}
    for (a,l,b,h),c in f.to_dict().items():
        x[a,l,b]=(x.get((a,l,b),0)+int(c)*pow(root,h,prime))%prime
    return Kp.from_dict(x)
def leading11(f):
    # T=v*U, v=1/h. Transform F_j to h^j F_j(1/h,U/h).
    def pack(j):
        d={(j-a-l,l,b,h):x for (a,l,b,h),x in f[j].to_dict().items()}
        check(all(i[0]>=0 for i in d))
        return ct(K.from_dict(d))
    a,b=pack(11),pack(13)
    @lru_cache(None)
    def go(s):
        if s==0:return 1+0*v
        n=11-s.bit_count()
        row=a if n<6 else b
        sh=n if n<6 else n-6
        u=0*v;sg=1
        for k in range(11):
            if s>>k&1:
                if sh<=k<sh+len(row):u+=sg*row[k-sh]*go(s^(1<<k))
                sg=-sg
        return K.from_dict({i:q for i,q in (u%phi).to_dict().items() if i[0]<12})
    check(not go(2047))
    go.cache_clear()
def aux(k):
    f=four(k,13)
    if k==1:leading11(f)
    L,d=base(k)
    S=(L*d-v*w)%phi
    for j in (11,13):
        for a in ct(f[j])[1:]:dquo(dic(a),dic(S))
    u=modthree(f[11]).resultant(modthree(f[13]),1)
    s=modthree(S)
    check(not u%s**5)
    u=u//s**5
    check(k!=1 or u.degrees()[0]==79)
    return u
def projs(F,h):
    K0=fq_default_ctx(modulus=fmpz_mod_poly_ctx(prime)([int(a) for a in h.coeffs()]))
    A0=fq_default_poly_ctx(K0)
    ans=[]
    for f in F:
        a=[K0.zero()]*(f.degrees()[0]+1)
        p=[K0.gen()**i for i in range(f.degrees()[2]+1)]
        for (i,_,j),c in f.to_dict().items():a[i]=a[i]+int(c)*p[j]
        ans.append(A0(a))
    return ans
def inspect(n,F):
    # pull back xyz to projective w; all univariate resultants are
    # computed directly in the residue field, with their given v degrees
    check(all((deg(f),0,deg(f,1))==modpol(f).degrees() for f in F))
    F=[modpol(f) for f in F]
    def uni(u):
        a=u.to_dict()
        return NP([int(a.get((0,0,i),0)) for i in range(1+u.degrees()[2])],prime)
    out=[uni(F[0].resultant(f,0)) for f in F[1:]]
    check(all(out))
    q=out[0].gcd(out[1])
    print(n,'degrees',out[0].degree(),out[1].degree(),'gcd',q.degree(),flush=True)
    if n=='4A':
        for h in (25,-25,29,-29):
            # Each vanishing content factor contributes deg_v(other)
            # to the determinant, plus the analogous reversed term.
            x=NP([(-pow(root,h,prime))%prime,1],prime)
            for j in range(2):
                e=F[0].degrees()[0]+F[j+1].degrees()[0]
                check(not out[j]%x**e)
                out[j]=out[j]//x**e
    d=out[0].gcd(out[1])
    roots0={0, red((-B*inv(G))%mod)}
    roots0.update(pow(root,h,prime) for h in range(1,60,2))
    if n in ('AAA','AAD','BBA','4A','4B'):
        Y=r(4) if n=='AAD' else E
        p0=NP([red(B*G%mod),red((B**2+G**2-Y**2)%mod),red(B*G%mod)],prime)
        roots0.update(int(x) for x,l in p0.roots())
    for x in roots0:
        m=NP([-x%prime,1],prime)
        while not d%m:d=d//m
    if n[0]!='4':
        check(d.degree()==0)
        return
    print('extra factors',[(x.degree(),k) for x,k in d.factor()[1]],flush=True)
    u=aux(1 if n=='4A' else 2)
    for h,k in d.factor()[1]:
        check(h.degree()>1)
        a,b,c,e=projs(F+[u],h)
        check(a.gcd(b).gcd(c).gcd(e).degree()==0)
        check(e.degree()==79 if n=='4A' else a.degree()==F[0].degrees()[0])


def main():
    check(fmpz(prime).is_prime() and not red(mod))
    check(len({pow(root,h,prime) for h in range(60)})==60)
    for i in (1,2,3,4,6):check(all(c.denominator==1 for c in inv(r(i)).coeffs()))
    pairs()
    for n in ('AAA','AAB','AAC','AAD','BBA','ABC','4A','4B'):
        F=exact(n)
        inspect(n,F)
        report(n,F)
    print('PASS')

if __name__=='__main__':main()
