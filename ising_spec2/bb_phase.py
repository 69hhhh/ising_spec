"""Exact algebra for the BB comparison. No analytic assertions are tested."""
import sympy as S
from ward_pairs import check, r, z, mod, C, val
from ad_linear import power, add, sub, mul, prod, sq, E, O, X, gcd

def triple():
    # zeta -> 2 mod 61 and ordinary, unweighted rest-frame coordinates
    v=S.Symbol('v')
    check(S.n_order(2,61)==60)
    c=lambda j:(pow(2,6*j,61)+pow(2,-6*j,61))%61
    M=2*c(1)%61
    a=lambda q:S.Poly(q,v,modulus=61).as_expr()
    p=[3,M,M*M-2*M*v]
    for j in range(3,12):p.append(a(M*p[-1]-M*v*p[-2]+v*p[-3]))
    f,g=[a(p[j]-2*c(j)) for j in [7,11]]
    check(M==27 and f==-23*v**3-15*v**2+8*v+28 and g==30*v**5+25*v**3+11*v**2+26*v)
    check(S.resultant(f,g,v)%61==42)
    print("AAA at BB, mod 61:",M,f,g,42)
def contact():
    u,v=S.symbols('u v')
    def h(i):
        t=(1+i*u)*(1+i*v)
        return (1+i*u)**7*(1-7/t+14/t**2-7/t**3)
    j=S.cancel((h(1)+h(-1)-2)/(u*v-1)**2)
    check(S.denom(j).has(u)==False)
    check(S.cancel(j.subs(v,1/u)+14*u**2*(u**4+2*u**2+3)/(u**2-1))==0)
    print("second contact",S.factor(j.subs(v,1/u)))
def ab():
    # used also for the AAB pole count
    def diff(j):
        L,U=power(2,j);A,W=power(1,j);check(not W)
        L=sub(L,A)
        return add(sq(L),mul(U,add(mul(L,[E-prod(r(2),r(2)),E]),mul(X,U))))
    x=lambda l:(E+r(2)**2+r(2)*C(l))%mod
    G=gcd(diff(7),diff(11))
    q=[O]*4+[E]
    for l in (24,18,14,26):q=mul(q,sq([-x(l),E]))
    check(G==mul(q,[-x(30),E]))
    check(all(x(l)==prod(r(i),r(i)) for i,l in enumerate((24,18,14,8),1)))
    check(val(x(26))<1 and val(x(30))<1)
    print('AB vs AA:',len(G)-1,'verified')
    table=[]
    for h in range(30):
        k=abs(h-6);l=min(h+6,60-h-6)
        if k in [24,18,14,8] or l in [24,18,14,8]:table.append((h,k,l))
    check(table==[(2,4,8),(8,2,14),(12,6,18),(14,8,20),(18,12,24),(20,14,26),(24,18,30)])
    for h,i in [(2,6),(8,5),(14,4),(20,2),(24,1)]:check((r(2)*C(h//2)-r(i))%mod==0)
    print('BB',table)
if __name__=='__main__':
    triple()
    contact()
    ab()
