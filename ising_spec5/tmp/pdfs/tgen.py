from functools import cache
from math import comb
import universal_ff as U
from fractions import Fraction as Q
from collections import defaultdict
import sys

@cache
def drv(v,i):
    if i==0:
        return {v:1}
    r=defaultdict(int)
    for w,x in drv(v,i-1).items():
        for u,a in U.diff(w):
            r[u]+=a*x
    assert all(c%i==0 for c in r.values())
    return {u:c//i for u,c in r.items()}

def generate(c,d,p):
    # marker (1,) stands for the full P
    @cache
    def L(j,v):
        if j==0:
            return {v:sum(v)}
        if v==(1,):
            out=defaultdict(int)
            for vv,aa in [((2,2,2),64),((3,3),d)]:
                for w,x in L(j,vv).items():out[w]+=x*aa
            return out
        if j==-1:
            out=defaultdict(int)
            for u,b in U.diff(v):out[u]+=b
            return out
        if j<0:return dict(U.prepend(-j,v))
        if not v:return {}
        a=v[0];w=v[1:];out=defaultdict(int)
        for u,x in L(j,w).items():
            for uu,y in U.prepend(a,u):out[uu]+=x*y
        for u,x in L(j-a,w).items():out[u]+=(j+a)*x
        if j==a:out[w]+=c*(a**3-a)*pow(12,-1,p)
        return out
    @cache
    def apply(v,i,w):
        if not w:
            if i==0:return {}
            if v==(1,):
                out=defaultdict(int)
                for vv,aa in [((2,2,2),64),((3,3),d)]:
                    for u,x in drv(vv,i-1).items():out[u]+=x*aa
                return out
            return drv(v,i-1)
        a=w[0];tail=w[1:];out=defaultdict(int)
        h=6 if v==(1,) else sum(v)
        for u,x in apply(v,i,tail).items():
            for uu,y in U.prepend(a,u):out[uu]+=x*y
        for u,x in apply(v,i+a,tail).items():out[u]+=x*((a-1)*(h-1)-i)
        for j in range(1,h+1):
            for vv,aa in L(j,v).items():
                k=aa*(-1)**j*comb(a+j-1,j+1)%p
                if not k:continue
                for u,x in apply(vv,i+a+j,tail).items():out[u]+=x*k
        return {u:x%p for u,x in out.items() if x%p}
    def act(w):
        return {u:x*pow(5,-1,p)%p for u,x in apply((1,),0,w).items()}
    return act
def test(p):
    from sympy import symbols, factor,Poly
    # action depends on c, d, c*d (no c*c)
    AA=[generate(c,d,p) for c,d in [(0,0),(1,0),(0,1),(1,1),(2,0)]]
    @cache
    def F(w):
        out=defaultdict(lambda:[0]*5)
        for i,x in enumerate(AA):
            for k,b in x(w).items():out[k][i]=b
        return list(out.items())
    def run(t):
        c=(13-6*(t+pow(t,-1,p)))%p
        d=(12*t-40+192*pow(t,-1,p))%p
        U.act=lambda w:{v:((1-c)*((1-d)*a+d*f)+c*((1-d)*b+d*g)+c*(c-1)//2*(z+a-2*b))%p for v,(a,b,f,g,z) in F(w)}
        return U.solve(p+2,p)
    data=[run(t) for t in range(1,p)]
    print(p, data, 'roots',[i+1 for i,n in enumerate(data) if not n],flush=True)
    x=symbols('x')
    print('Ising t',3*pow(4,-1,p)%p,'P',factor(sum(-sum(n*pow(t,(p-1)//2-j,p) for t,n in enumerate(data,1))*x**j for j in range(p-1)),modulus=p),flush=True)
for arg in sys.argv[1:]:test(int(arg))


