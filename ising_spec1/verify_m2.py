"""python verify_m2.py input.json  or  python verify_m2.py --demo
JSON keys: R (positive integer), Q (certified positive upper bound on Q(d,R)),
K (four pairs [lo,hi] for K(t),...,K(t+3)). Use strings for fractions
and decimals. External bounds and model assumptions are not checked here.
"""
from fractions import Fraction as F
import json
import sys


def check(R, Q, K):
    q = F(Q)
    if type(R) is not int or R < 1 or q <= 0 or len(K) != 4:
        raise ValueError("invalid R, Q or number of intervals")
    bounds = [(F(l), F(u)) for l,u in K]
    if any(l <= 0 or l > u for l,u in bounds):
        raise ValueError("invalid positive bounds")
    l,u = zip(*bounds)
    low = [l[i]*l[i+2] - u[i+1]**2 for i in (0,1)]
    high = [u[i]*u[i+2] - l[i+1]**2 for i in (0,1)]
    if any(v < 0 for v in high):
        raise ValueError("inconsistent with log convexity")
    if min(low) <= 0:
        return False
    ratio = low[1]/high[0]
    if ratio >= 1:
        raise ValueError("inconsistent with positive masses")
    return ratio**R > q**3


def demo():
    # Synthetic spectra with exp(-m1)=1/2. Exact threshold at exp(-m2)=1/4.
    R = 12
    for a, expected in [(F(1,3), True), (F(1,4), False), (F(1,5), False)]:
        vals = [F(1,2)**i + a**i for i in range(2,6)]
        for err in (F(0), F(1,10**10)):
            result = check(R,F(1,2)**R,[(v-err,v+err) for v in vals])
            if result != expected:
                raise ArithmeticError("unexpected test result")
        print("synthetic exp(-m2) =",a, "passes:", result)
    if check(R,F(1,2)**R,[(F(1,2)**i,)*2 for i in range(2,6)]):
        raise ArithmeticError("single atom")


if __name__ == "__main__":
    if sys.argv[1:] == ["--demo"]:
        demo()
    else:
        with open(sys.argv[1], encoding="utf-8-sig") as f:
            data = json.load(f,parse_float=str)
        print("PASS given input bounds" if check(**data) else "INCONCLUSIVE")
