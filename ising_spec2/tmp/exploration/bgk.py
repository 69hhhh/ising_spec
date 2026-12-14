from af_known import *
from af_known import powerpair,remgcd,red,prime,root
from ward_pairs import C,conj
from flint import nmod_mpoly_ctx as CT
from itertools import combinations_with_replacement as pairs
B,G=r(2),r(6)
def pair(i,k,j):
    t,q=powerpair(2,6,j)
    a,b=powerpair(i,k,j)
    a,b=sub(t,a),sub(b,q)
    return add(sq(b),mul(a,add(mul(b,t),mul(a,q))))
def roots(f):
    p=nmod_poly([red(x) for x in f],prime)
    return p
def S(h):return (B**2+G**2+B*G*C(h))%mod
def show(p):
    a=[]
    for h in [-1]+list(range(31)):
        x=nmod_poly([0 if h==-1 else -red(S(h))%prime,1],prime)
        n=0
        while not p%x:p=p//x;n+=1
        if n:a.append((h,n))
    print('known',a,'left',p.degree(),p.roots())
def dou():
    for i,k in pairs([1,2,3,4],2):
        D=[pair(i,k,j) for j in [7,11]]
        d=roots(D[0]).gcd(roots(D[1]))
        print(i,k,flush=True);show(d)
if __name__=='__main__':dou()

K=CT.get(('v','t','z'),prime)
v,t,w=K.gens()
def Syl0(f,g,i,l,m):
    # substitute T/w variable names
    print('pre', f.degrees(),g.degrees())
    return f.resultant(g,i)
def resz(h,idx=0):
    return nmod_poly([int(h.to_dict().get((0,0,i),0)) for i in range(1+h.degrees()[2])],prime)
def examine(h):
    d=h.degree()
    if d>300:print('deg',d)
    a={}
    for u in range(60):
        q=nmod_poly([-pow(root,u,prime)%prime,1],prime)
        n=0
        while h and not h%q:h=h//q;n+=1
        if n:a[u]=n
    print('gcd',d,'known',a,'rest',h.degree(),h.factor()[1][:10] if h.degree()<120 else h.roots()[:20],flush=True)
def y(i,j):return red(r(i,j))
def rc(i,j):return red(prod(r(i,j),inv((r(i)**j)%mod)))
def base(k):
    L=y(6,1)+y(2,1)*w-v
    d=(w*y(6,1)+y(2,1))*v-w*y(k,1)**2
    return L,d
def goal(j):return y(2,j)*w**j+y(6,j)
def tri(i,k,upto=13):
    L,d=base(k)
    A,B=2+0*v,L
    f={}
    for j in range(2,upto+1):
        A,B=B,B*L*(d if j%2==0 else 1)-A*L*w*v*y(i,1)**2
        if j in chi:f[j]=B*rc(i,j)+d**(j//2)*(rc(k,j)*v**j-goal(j))
    return f
def abc(upto=13):
    a,d=base(3)
    L=a*d+(1-y(2,1)**2)*w*v;H=a*v*w
    c0,t0,c1,t1=1,1,0,0
    f={}
    for j in range(1,upto+1):
        c0,c1=-c1*H,d*c0+c1*L
        t0,t1=t0*a*d+t1*H,t1*a*d-t0*d-t1*L
        if j in chi:
            u,q=c0+t0*rc(2,j)+d**j*(rc(3,j)*v**j-goal(j)),c1+t1*rc(2,j)
            f[j]=(d*u*u+q*(q*H+u*L))//d**(j+1)
    return f
def three():
    for i,k in [(1,1),(1,2),(1,3),(1,4),(2,1),(0,0)]:
        f=tri(i,k) if i else abc()
        print('trip',i,k,[(j,p.degrees()) for j,p in f.items()])
        u=[resz(f[7].resultant(f[j],0)) for j in (11,13)]
        print([q.degree() for q in u])
        examine(u[0].gcd(u[1]))

def four(k,upto=13):
    L,d=base(k)
    ts=v*t*w
    a=[3+v*0,L,L*L-2*t*d]
    f={}
    for j in range(3,upto+1):
        a.append(L*a[-1]-t*d*a[-2]+ts*a[-3])
        if j in chi:f[j]=a[-1]+rc(k,j)*v**j-goal(j)
    return f
def four0(k):
    f=four(k)
    L,d=base(k)
    print("deg",[(j,p.degrees()) for j,p in f.items()])
    R=[]
    for j in (11,13):
        q=f[7].resultant(f[j],1)
        print(q.degrees())
        for h in (d,L*d-v*w,w,w*y(6,1)+y(2,1),v):
            n=0
            while q and not q%h:q=q//h;n+=1
            print(h,n)
        print('res',q.degrees(),flush=True)
        R.append(q)
    return R

def four1(k):
    L,d=base(k)
    f=four(k,17)
    P=[]
    for j in (11,13,17):
        q=f[7].resultant(f[j],1)
        for h in (d,L*d-v*w):
            n=0
            while q and not q%h:q=q//h;n+=1
            print(n,end=' ')
        print('res',q.degrees(),flush=True)
        P.append(q)
    r=[resz(P[0].resultant(q,0)) for q in P[1:]]
    print('deg',[i.degree() for i in r],flush=True)
    a=r[0].gcd(r[1])
    examine(a)
    print(a.factor()[1][:35],flush=True)

def extra(k):
    L,d=base(k)
    f=four(k,17)
    P=[]
    for j in (11,13,17):
        q=f[7].resultant(f[j],1)
        for h in (d,L*d-v*w):
            while q and not q%h:q=q//h
        P.append(q)
    A= nmod_poly([442225,353956,299199,181219,121153,707523,1],prime)
    if k==2:
        A=nmod_poly([1],prime)
        for x,y in [(562,960420),(260965,765075),(654008,671085),(785491,975210)]:A*=nmod_poly([y,x,1],prime)
    def cond(m):
        a=resz(m).gcd(A)
        return a.degree()
    for q in P:
        print('v leading',cond(K.from_dict({(0,0,c):x for (a,b,c),x in q.to_dict().items() if a==q.degrees()[0]})))
        print('v0',cond(q.subs({'v':0})))
        for r0 in [L,d,L*d-v*w,L*d+v*w]:
            print(r0,cond(q.resultant(r0,0)))
    print('AA',cond(tri(1,k)[7].resultant(tri(1,k)[11],0)))

def P4(k):
    L,d=base(k)
    f=four(k,17)
    P=[]
    for j in (11,13,17):
        q=f[7].resultant(f[j],1)
        for h in (d,L*d-v*w):
            while q and not q%h:q=q//h
        P.append(q)
    return P
def ml(p,z0,v0):
    e=p.compose(v+v0,t,w+z0)
    m=min(sum(i) for i in e.monoms())
    return m
def mkq(a):
    return nmod_poly([int(c) for c in a],prime)
def em(P,x):
    q=[]
    for f in P:
        D=f.subs({'z':x}).to_dict()
        b=mkq([D.get((i,0,0),0) for i in range(f.degrees()[0]+1)])
        q.append(b)
    return q
def checkm(P,x):
    q=em(P,x)
    if not all(q):return print('zero!')
    a=q[0].gcd(q[1]).gcd(q[2])
    b=q[0].gcd(q[1])
    terms=[(int(c),[ml(f,x,int(c)) for f in P]) for c,r in b.roots()]
    print("v0",[(k,v) for k,v in terms],"mult",sum(d[0]*d[1] for _,d in terms),"other",[(t.degree(),n) for t,n in b.factor()[1] if t.degree()>1],"defect",[f.degrees()[0]-u.degree() for f,u in zip(P,q)],flush=True)
def investigate(k):
    p=P4(k)
    for h in [7,9,11,13,15,17,19,21,23,25,27,29,0,-1,-2,-3]:
        print(k,h,end=' ')
        x=pow(root,h,prime) if h>0 else [0,626659,729526,60936][-h]
        checkm(p,x)
