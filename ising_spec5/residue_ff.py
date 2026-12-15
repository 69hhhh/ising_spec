"""Residue polynomial on F_p^*. Check the proposed factorization at four primes."""
from functools import cache
from math import comb
import universal_ff as U

from collections import defaultdict
from universal_ff import check

@cache
def drv(v,i):
    if i==0:
        return {v:1}
    r=defaultdict(int)
    for w,x in drv(v,i-1).items():
        for u,a in U.diff(w):
            r[u]+=a*x
    check(all(c%i==0 for c in r.values()), 'divided translations')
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
    # A term has at most two central contractions for [2,2,2],
    # or one for [3,3]. Recover the whole action from five values.
    sample=[generate(c,d,p) for c,d in [(0,0),(1,0),(0,1),(1,1),(2,0)]]
    @cache
    def table(w):
        out=defaultdict(lambda:[0]*5)
        for i,x in enumerate(sample):
            for k,b in x(w).items():
                out[k][i]=b
        return list(out.items())
    def run(t):
        c=(13-6*(t+pow(t,-1,p)))%p
        d=(12*t-40+192*pow(t,-1,p))%p
        def action(w):
            return {v:((1-c)*((1-d)*a+d*f)+c*((1-d)*b+d*g)+c*(c-1)//2*(z+a-2*b))%p
                    for v,(a,b,f,g,z) in table(w)}
        return U.solve(p+2,p,action)
    data={t:run(t) for t in range(1,p)}
    n=(p-3)//2
    check(data[2]==-3*pow(2,-(p+3)//2,p)%p,('leading coefficient',p))
    for t in range(1,p):
        check(data[t]==data[4*pow(t,-1,p)%p],('duality',p,t))
        if t==2:
            continue
        y=(t+2)*pow(t-2,-1,p)%p
        rhs=data[2]*y*y
        for a in range(4,p-5,6):
            rhs=rhs*(y-a)*(y-a-1)**2*(y-a-2)**2*(y-a-3)%p
        check((pow(y*y-1,n,p)*data[t]-rhs)%p==0,('factorization',p,t))
    print(f"p={p}: leading={data[2]}, degree={2*n}, Ising={data[3*pow(4,-1,p)%p]}, "
          f"{p-1} values checked",flush=True)
    return data

if __name__=="__main__":
    import gc
    for p in (11,17,23,29):
        test(p)
        gc.collect()
    print("Residue polynomial identities checked at four primes.")

