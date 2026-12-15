"""Finite channel tests for the annulus with two spectator labels.
All numbers belong to Q(sqrt(2)) inside the field of fusion.py.
"""
from itertools import product
from fusion import F, fuse, labels, h, u, o

def star(a,c):
    v=fuse(a,c)
    assert len(v)==1
    return v[0]

def valid(a,c,b,t):
    return t in fuse(star(a,c),b)

def flip(a,c,b,t):
    return F(a,c,b,t,star(a,c),star(c,b))

def L(x,a,A,c,b,t,s):
    if not valid(a,c,b,t) or not valid(A,c,b,s):
        return o
    return flip(a,c,b,t)*flip(A,c,b,s)*F(x,a,star(c,b),s,A,t)

def R(y,b,B,c,a,t,s):
    if not valid(a,c,b,t) or not valid(a,c,B,s):
        return o
    return F(star(a,c),b,y,s,t,B)

def associate():
    counts=[0,0,0]
    for a,c,b,t in product(labels,(0,2),labels,labels):
        if not valid(a,c,b,t):continue
        for x,y in product(labels,repeat=2):
            for A in fuse(y,a):
                for D in fuse(x,A):
                    for z in fuse(x,y):
                        for s in fuse(z,t):
                            p=sum((F(x,y,t,s,z,k)*L(y,a,A,c,b,t,k)*L(x,A,D,c,b,k,s)
                                   for k in fuse(y,t)),o)
                            q=F(x,y,a,D,z,A)*L(z,a,D,c,b,t,s)
                            assert p==q,(a,c,b,t,x,y,A,D,z,s)
                            counts[0]+=1
            for B in fuse(b,y):
                for D in fuse(B,x):
                    for z in fuse(x,y):
                        for s in fuse(z,t):
                            p=sum((F(x,y,t,s,z,k)*R(y,b,B,c,a,t,k)*R(x,B,D,c,a,k,s)
                                   for k in fuse(y,t)),o)
                            q=F(x,y,b,D,z,B)*R(z,b,D,c,a,t,s)
                            assert p==q,(a,c,b,t,x,y,B,D,z,s)
                            counts[1]+=1
            for A in fuse(x,a):
                for B in fuse(b,y):
                    for v in fuse(x,t):
                        for s in fuse(v,y):
                            p=sum((F(x,t,y,s,v,k)*R(y,b,B,c,a,t,k)*L(x,a,A,c,B,k,s)
                                   for k in fuse(t,y)),o)
                            q=L(x,a,A,c,b,t,v)*R(y,b,B,c,A,v,s)
                            assert p==q,(a,c,b,t,x,y,A,B,v,s)
                            counts[2]+=1
    print("Associativity left/right and mixed change of ordering",counts,"PASS")


d=[u,h,u]
S=[[u/2,h/2,u/2],[h/2,o,-h/2],[u/2,-h/2,u/2]]
def adjoints():
    counts=[0,0]
    for a,c,b,t,s in product(labels,(0,2),labels,labels,labels):
        for A in fuse(1,a):
            p=L(1,a,A,c,b,t,s)
            q=L(1,A,a,c,b,s,t)
            assert p*p*d[s]*d[a]==q*q*d[t]*d[A]
            assert p==q or p==h*q or q==h*p
            counts[0]+=int(bool(p))
        for B in fuse(1,b):
            p=R(1,b,B,c,a,t,s)
            q=R(1,B,b,c,a,s,t)
            assert p*p*d[s]*d[b]==q*q*d[t]*d[B]
            assert p==q or p==h*q or q==h*p
            counts[1]+=int(bool(p))
    print("Positive rescaling of opposite arrows",counts,"PASS")


def spectator():
    counts=0
    for a,b,t,s,x,y in product(labels,labels,labels,labels,(0,2),(0,2)):
        p=sum((L(x,a,a,c,b,t,s)*R(y,b,b,c,a,s,t) for c in (0,2)),o)
        q=u*sum(valid(a,c,b,t) for c in (0,2)) if (x,y)==(0,0) and t==s else o
        assert p==q,(a,b,t,s,x,y)
        counts+=1
    for a,b,j in product(labels,repeat=3):
        p=sum((S[t][j] for c in (0,2) for t in fuse(star(a,c),b)),o)
        q=2*S[a][j]*S[b][j]/S[0][j] if j!=1 else o
        assert p==q
    print("Two spectator traces",counts,"channels and 27 modular weights PASS")


if __name__=="__main__":
    if not __debug__:raise RuntimeError("Python assertions required")
    associate()
    adjoints()
    spectator()
