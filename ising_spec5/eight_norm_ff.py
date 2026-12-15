"""Positive-spin obstruction to a three-slot limit and the finite mass budgets."""
from itertools import combinations_with_replacement
from sympy import Poly, resultant, symbols
from finite_table_ff import p, x, w, vector, powers_n, budget

def positive_three():
    P,a,b,c=symbols("P a b c")
    ns=(7,11,13)
    fs=[powers_n((P,x,w),k)-d for k,d in zip(ns,(a,b,c))]
    rs=[Poly(resultant(fs[0],f,w),x) for f in fs[1:]]
    assert [r.degree() for r in rs]==[9,11]
    assert rs[0].LC()==5929*(a-P**7) and rs[1].LC()==57967*(a*P-P**8)
    h=[vector([(1,1),(4,1)],s) for s in (1,)+ns]
    sub=dict(zip((P,a,b,c),h))
    red=[Poly(r.as_expr().subs(sub),x,modulus=p) for r in rs]
    assert [r.degree() for r in red]==[9,11]
    assert [int(r.LC())%p for r in red]==[642545,902559]
    assert red[0].gcd(red[1]).degree()==0
    print("A4 at equal parameter, spins 1,7,11,13 modulo",p,h)
    print("Resultant degrees 9,11; leading coefficients 642545,902559; GCD = 1")

def mixed_budgets():
    cost=(0,1,2,2,3,3,4,4,5)
    for d in (1,2):
        for k in range(6 if d==1 else 3):
            T=(1,)*k+(4,)*d
            assert budget(T,1)<8
            competing=[]
            for l in range(len(T)+1,8):
                for L in combinations_with_replacement(range(1,9),l):
                    if budget(L,0)>budget(T,1):
                        continue
                    assert budget(L,1)<=budget(T,0)
                    e=sum(cost[i] for i in L)
                    assert e<k+3*d, (T,L,e)
                    competing.append((L,e))
            base=((1,1),) if d==1 else ((1,1,1),(1,1,2),(1,1,3),(1,1,4),
                 (1,2,2),(1,2,3),(1,1,1,1),(1,1,1,2))
            assert {L for L,e in competing}=={(1,)*k+b for b in base}
            hi=max(e for L,e in competing)
            print(T, "larger tables",len(competing),"maximum expanded length",hi,
                  "target length",k+3*d)
    print("AA44 versus seven A, and all budgets passed")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Use the standard interpreter")
    positive_three()
    mixed_budgets()
