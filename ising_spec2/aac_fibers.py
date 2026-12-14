"""Auxiliary computations for the AAC output. Exact arithmetic over Q(sqrt(5))."""
from ward_pairs import r,z,mod,check,inv,val
import sympy as sp
from functools import reduce
x,y,t,b=sp.symbols("x y t b")
def norm(q):
    return sp.rem(q,b*b-b-1,b).expand()
p=[3,t,t*t-2*x]
for j in range(3,14):p.append(sp.expand(t*p[-1]-x*p[-2]+y*p[-3]))
def d(j):return norm((b if j%10 in (1,9) else 1-b)*(b-1)**j)
J=(7,11,13)
H=[p[j].subs(t,1)-d(j) for j in J]
def gcdX(P):
    sub=[sp.Poly(q.subs(b,(1+sp.sqrt(5))/2),x,extension=sp.sqrt(5)) for q in P]
    return reduce(sp.gcd,sub).monic()
def main():
    # AAB leading triple; B normalized to -1
    M=gcdX([q.subs(y,0) for q in H[:2]])
    check(M==gcdX([x-2+b]))
    print('AAB pair gcd',M)
    # four divergent variables AAAB
    M=gcdX([norm(sp.resultant(H[0],q,y)) for q in H[1:]])
    check(M==gcdX([(x-2+b)*(x+1-b)*(x*x-x+2-b)]))
    print('AAAB gcd',M)
    for mod0,index,Y in ((x-2+b,1,0),(x+1-b,2,2*b-3),(x*x-x+2-b,1,(2-b)*x)):
        def red(q):return norm(sp.rem(q,mod0,x))
        q=red(sp.rem(H[index],H[0],y))
        check(sp.degree(q,y)==1 and gcdX([mod0,q.coeff(y)]).degree()==0)
        check(red(q.subs(y,Y))==0)
        print(' x restriction',mod0,'y',Y)
        if Y==0:continue
        def rec(q):return red(q.subs({t:1,y:Y}))
        check(all(rec(g)==0 for g in H))
        M=sp.Matrix([[rec(sp.diff(p[j],v))/j for v in (t,x,y)] for j in J])
        D=red(M.det())
        print(' Jacobian divided by 7*11*13',D)
        check(gcdX([mod0,D]).degree()==0)
    # Distinguish spin rows for leading triples and pairs
    def co(i,j):return r(i,j)*inv(r(i)**j%mod)%mod
    for i in (1,2,3):
        for j in J:check(co(i,j)!=0)
        for k in (1,2,3):
            if i!=k:check(co(i,7)!=co(k,7))
            check(co(i,7)!=64*co(k,7))
        if i>1:check((co(i,11)**3-co(i,7)*co(i,13)**2)%mod!=0)
    for i in (1,2):
        check((co(i,7)*r(3)**7-r(3,7))%mod!=0)
    check(1<val(r(2))<val(r(3))<2)
    check(val(r(2,7))<0)
    print('PASS')
if __name__=='__main__': main()

