
from flint import fmpq_poly as P, fmpz_poly
from functools import lru_cache
from itertools import combinations
from math import prod,cos,sin,pi,sqrt
mod=P(fmpz_poly.cyclotomic(60))
@lru_cache(None)
def z(k):return P([0,1])**(k%60)%mod
def C(k):return z(k)+z(-k)
def S(k):return z(k)-z(-k)
def inv(x):
    g,u,v=x.xgcd(mod)
    assert g==1
    return u
I=[[],[0],[6,-6],[1,-1],[5,3,-9],[2,0,-2],[5,3,1,-11],[3,1,-1,-3],[4,2,0,-2,-4]]
chi=[7,11,13,17,19,23,29]
@lru_cache(None)
def r(i,s=1):return sum((z(s*k) for k in I[i]),P([]))
def val(x):return sum(float(v)*cos(k*pi/30) for k,v in enumerate(x.coeffs()))
def trim(p):
    while p and not p[-1]:p.pop()
    return p
def scale(p,a):return trim([(x*a)%mod for x in p])
def sub(p,q):return trim([(p[i] if i<len(p) else P([]))-(q[i] if i<len(q) else P([])) for i in range(max(len(p),len(q)))])
def mul(p,q):
    g=[P([]) for _ in range(len(p)+len(q)-1)]
    for i,x in enumerate(p):
        for j,y in enumerate(q):g[i+j]+=x*y
    return trim([t%mod for t in g])
def monic(p):return scale(p,inv(p[-1])) if p else []
def rem(p,q):
    q=monic(q)
    while len(p)>=len(q):p=sub(p,[P([])]*(len(p)-len(q))+scale(q,p[-1]))
    return p
def gcd(p,q):
    while q:p,q=q,rem(p,q)
    return monic(p)
def powdiff(i,j,s):
    x=r(i)**2%mod;y=r(j)**2%mod
    U,V=[P([]),x],[x-y,P([1])]
    p,q=[],[P([1])]
    for h in range(s-1):
        p,q=q,sub(mul(q,V),mul(p,U))
    return scale(q,r(i,s)*inv(r(i)**s%mod)%mod)
def track(i,j,k,l):
    m=(r(i)*z(k)+r(j)*z(-l))%mod
    if m in [r(j) for j in range(1,9)]:return [r(j) for j in range(1,9)].index(m)+1
    return round(val(m),6)
def rows(i,j):
    return [(k,l,track(i,j,k,l)) for k in range(1,30) for l in range(1,30-k) if (r(i)*S(k)-r(j)*S(l))%mod==0]
if __name__=='__main__':
 for i,j in combinations(range(1,9),2):
    p=[];lens=[]
    for s in chi[:2]:
        p=gcd(p,sub(powdiff(i,j,s),powdiff(j,i,s)));lens.append(len(p)-1)
    hits=rows(i,j)
    for k,l,h in hits:
        m=(r(i)*z(k)+r(j)*z(-l))%mod
        assert not rem(p,[-(m*m%mod),P([1])])
    print(i,j,lens,len(hits),hits,flush=True)

