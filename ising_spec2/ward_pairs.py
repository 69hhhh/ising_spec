"""Mixed Ward constraints for 28 pairs. Exact algebra with certified real ordering.
No hypothesis concerning the existence of vertices is checked in this program.
"""

from flint import fmpq_poly as P, fmpz_poly
from functools import lru_cache
from itertools import combinations
from flint import arb,ctx, fmpq_mat
from collections import Counter
from pathlib import Path
from certificate import check
import json
ctx.prec=180
mod=P(fmpz_poly.cyclotomic(60))
@lru_cache(None)
def z(k):return P([0,1])**(k%60)%mod
def C(k):return z(k)+z(-k)
def S(k):return z(k)-z(-k)
def inv(x):
    g,u,v=x.xgcd(mod)
    check(g==1)
    return u
I=[[],[0],[6,-6],[1,-1],[5,3,-9],[2,0,-2],[5,3,1,-11],[3,1,-1,-3],[4,2,0,-2,-4]]
chi=[7,11,13,17,19,23,29]
@lru_cache(None)
def r(i,s=1):return sum((z(s*k) for k in I[i]),P([]))
def val(x):return sum(arb(v)*(k*arb.pi()/30).cos() for k,v in enumerate(x.coeffs()))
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


def conj(x):return sum((v*z(-j) for j,v in enumerate(x.coeffs())),P([]))
def auto(x,s):return sum((v*z(j*s) for j,v in enumerate(x.coeffs())),P([]))
def roots(i,j):
    return [(k,l) for k in range(1,30) for l in range(1,30-k) if (r(i)*S(k)-r(j)*S(l))%mod==0]
def ward(i,j,s):return sub(powdiff(i,j,s),powdiff(j,i,s))
def verify():
    atoms={str(i):r(i) for i in range(1,9)}
    base=[P([1]),C(6),C(1),C(6)*C(7),C(6)*C(4),C(6)*C(1),C(6)**2*C(7),C(6)**2*C(4)]
    check(all(r(i)==base[i-1]%mod and conj(r(i))==r(i) for i in range(1,9)))
    check(fmpq_mat([[r(i)[k] for k in range(16)] for i in range(1,9)]).rank()==8)
    check(all(val(r(i))<val(r(i+1)) for i in range(1,8)))
    for cl in ([1,2,5,8],[3,4,6,7]):
        for h,k in combinations(cl,2):
            atoms[f'{k}-{h}']=r(k)-r(h)
            atoms[f'{k}+{h}']=r(k)+r(h)
    check(all(val(x)>0 for x in atoms.values()))
    check(all(x!=y for x,y in combinations(atoms.values(),2)))
    hits=Counter(); results={}; windows={'12':('2',4),'13':('2.5',5),'23':('2',6),
                                         '16':('3.3',7),'45':('3',8),'26':('4',8)}
    degrees=Counter()
    for i,j in combinations(range(1,9),2):
        p=ward(i,j,7);q=ward(i,j,11);g=gcd(p,q)
        check(len(p)==7 and len(q)==11)
        block=[];prod=[P([1])];prev=arb(20)
        for k,l in sorted(roots(i,j),key=lambda a:sum(a)):
            v=(r(i)*z(k)+r(j)*z(-l))%mod
            tag,=[nm for nm,x in atoms.items() if v==x]
            check(v==conj(v) and abs(val(r(i))-val(r(j)))<val(v) and val(v)<val(r(i))+val(r(j)))
            check(val(v)<prev)
            prev=val(v)
            for s in chi:
                check((r(i,s)*z(s*k)+r(j,s)*z(-s*l))%mod==auto(v,s))
                check(auto(v,s)==conj(auto(v,s)))
            prod=mul(prod,[-(v**2%mod),P([1])])
            hits[tag]+=1
            block.append([k,l,tag])
        check(prod==g)
        degrees[len(block)]+=1
        pair=str(i)+str(j)
        print(pair,len(g)-1,' '.join(f'{a},{b}:{name}' for a,b,name in block))
        results[pair]=block
        if pair in windows:
            threshold,target=windows[pair]
            check(block[0][2]==str(target) and val(r(target))>arb(threshold))
            check(all(val(atoms[tag])<arb(threshold) for k,l,tag in block[1:]))
    check(len(results)==28 and set(hits)==set(atoms))
    check(all(hits[t]==(12 if len(t)==1 else 2) for t in atoms))
    check(sum(hits.values())==144 and degrees==Counter({6:16,4:12}))
    # A selection requiring only a larger third mass than the specified incoming pair.
    for pair,target in [('23','6'),('16','7'),('45','8')]:
        m=val(r(int(pair[1])))
        check(val(atoms[target])>m)
        check(all(v==pair[1] or val(atoms[v])<m for k,l,v in results[pair][1:]))
    check(val(r(3))<2 and val(r(4))>2 and val(r(4))<arb('2.5'))
    check(val(r(8)-r(5))>val(r(2)) and val(r(8)-r(5))<val(r(3)))
    check(val(r(4)-r(3))<1 and val(r(5)-r(2))<val(r(2)) and val(r(5)-r(2))>1)
    print('Degrees',dict(degrees),'distinct masses',len(hits),'all solutions',sum(hits.values()))
    print('Verified under the charge equations only. No nonvanishing test.')
    return results
if __name__=='__main__':
    out=verify()
    path=Path('data/ward_pairs.json')
    check(json.loads(path.read_text(encoding='utf8'))==out)

