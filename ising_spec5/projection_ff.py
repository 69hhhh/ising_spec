"""Exact Ising checks. This verification does not assume generic integrability."""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial
import json
from higher_kernel_ff import check, add, spin, modes, divide_translation
from universal_ff import solve, test_pair

def main():
    data=json.loads(Path(__file__).with_name("universal_ff.json").read_text(encoding="utf-8"))
    check(set(data)=={"31","37"},'missing input')
    for key,rows in data.items():
        s=int(key)
        J={tuple(w):Q(x) for x,w in rows}
        check(len(J)==len(rows) and J[(2,)*((s+1)//2)]==1,'normalisation')
        ns,ram={},{}
        for w,x in J.items():
            check(sum(w)==s+1 and min(w)>=2 and w==tuple(sorted(w,reverse=True)),'word')
            add(ns,modes(False,w),x/4**len(w))
            add(ram,spin(w,s),x/16**len(w))
        a=divide_translation(False,ns)[1]
        b=divide_translation(True,ram)[1]
        value=test_pair(J)*factorial(s)
        check(a and not b and value,('projection',s))
        print(f"s={s}: terms={len(J)}, NS remainder={len(a)}, R remainder={len(b)}, L={value}")
        spin.cache_clear()
        modes.cache_clear()
    for p,want in [(5,2),(11,0),(17,12),(23,0),(29,23)]:
        r=solve(p+2,p)
        c=solve(p+2) if p<=23 else {tuple(w):Q(x) for x,w in data["31"]}
        k=(p+3)//2
        last=p*c[(k,k)]
        check(last.numerator*pow(last.denominator,-1,p)%p==r==want,('last',p))
        l=p*factorial(p+2)*test_pair(c)
        check((l.numerator+2*r*l.denominator)%p==0 and l.denominator%p,'pair congruence')
        print(f"p={p}: rho={r}, confirmed by rational coefficient and NS projection")
    E={j for j in range(38) if abs(2*j-37) in (1,7,11,13,17,19,23,29,31,37)}
    A=E&{j-3 for j in E}
    B=A&{j-3 for j in A}
    check(len(E)==20 and len(A)==14 and A|{j+3 for j in A}==E, 'shifts')
    check({0,4,7,10}<=A and {7,10}<=A&{j+3 for j in A},'overlap')
    for F,end in ((A,64),(B,61)):
        check(set(range(7,end+1))<={i+j for i in F for j in E}, 'consecutive moments')
    print("Projections at 31 and 37, five residue tests, and 20-row exponent sets verified.")

if __name__=="__main__":
    main()
