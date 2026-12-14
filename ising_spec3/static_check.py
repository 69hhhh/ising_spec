"""Exact specialization of the sufficient polynomial in section 43.
The modular sample is a proof of non-identity, not an Ising spectral datum.
"""
import windows  # use the same local flint path as the other tests
from flint import nmod_poly
from large_cut import p,e,r,root
from math import comb

def linear(t):
    return nmod_poly([t%p,1],p)
def slot(j,k,a):
    t=linear(0)
    return e(j,7)*t**7-e(k,7)*(t-1)**7-a
def pair(j,k,a,b):
    t=linear(0)
    return slot(j,k,a).resultant(e(j,11)*t**11-e(k,11)*(t-1)**11-b)
def F(j,t,Ej):
    # F_j(t,P), where A-components have sum t-1 and product P
    coeff=[(e(8,j)*pow(t,j,p)-Ej-pow(t-1,j,p))%p]
    coeff.extend((-(-1)**i*(j*comb(j-i,i)//(j-i))*pow(t-1,j-2*i,p))%p
                 for i in range(1,j//2+1))
    return nmod_poly(coeff,p)
def resultant_at(k,t,E):
    a,b=F(7,t,E[0]),F(k,t,E[1 if k==11 else 2])
    assert t%p!=1 and a.degree()==3 and b.degree()==k//2
    return int(a.resultant(b))*pow(t-1,-3,p)%p
def interp(k,E):
    d=k//2+3*k-3
    vals=[resultant_at(k,i+2,E) for i in range(d+1)]
    a=nmod_poly([],p)
    b=linear(0)**0
    for i,y in enumerate(vals):
        x=i+2
        a+=b*((y-int(a(x)))*pow(int(b(x)),-1,p)%p)
        b*=linear(-x)
    assert a.degree()==d
    assert all(a(i)==resultant_at(k,i,E) for i in range(2,d+12))
    f=int(a(1))
    g=k**3*pow(e(8,7)-E[0],k//2,p)%p
    assert f in {g,(-g)%p}
    return a
pairs=((7,1),(8,1),(8,2),(8,3))
def evalall(E):
    factors=[sum(x*x for x in E)%p]+[(E[0]-e(j,7))%p for j in range(4,9)]
    factors.extend(int(pair(j,k,E[0],E[1])) for j,k in pairs)
    a,b=[interp(j,E) for j in (11,13)]
    factors.append(int(a.resultant(b)))
    z=1
    for a in factors:z=z*a%p
    return factors,z
def check():
    if not __debug__:raise RuntimeError('Use Python without -O')
    assert p==1000081 and root==860013 and all(p%i for i in range(2,1001))
    assert pow(root,60,p)==1 and all(pow(root,j,p)!=1 for j in (30,20,12))
    assert all(r(i) for i in range(1,9))
    assert all(e(i,j)!=e(k,j) for i,k in pairs for j in (7,11))
    E=(2,3,5)
    factors,z=evalall(E)
    print('Sample mod',p,'root',root,'E',E,'factors',factors,'product',z,flush=True)
    assert z
    for j,k in pairs:
        t=9
        A,B=[(e(j,m)*pow(t,m,p)-e(k,m)*pow(t-1,m,p))%p for m in (7,11)]
        assert pair(j,k,A,B)==0
    for x,y in [(3,5),(2,-2),(0,0),(6,6),(4,-5)]:
        t=(1+x+y)%p
        E=tuple((e(8,j)*pow(t,j,p)-pow(x,j,p)-pow(y,j,p))%p for j in (7,11,13))
        for j,zj in zip((7,11,13),E):assert F(j,t,zj)(x*y%p)==0
        assert evalall(E)[0][-1]==0
    assert 2+5+4*(7+11)+42*8+35*9==730
    print('Degrees 35,42. Degree bound 730. Degenerate and regular tests passed.')
    print('No unknown physical static values tested.')
if __name__=='__main__':check()
