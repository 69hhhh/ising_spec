"""Rational lower bound for the first three normalized stress weights.

No quadrature or floating point arithmetic.  A uniform left sum after the
phase substitution bounds the logarithm. Exponentiation uses integer powers.
"""
from fractions import Fraction as Q
from math import factorial, isqrt

N = 64
D = 10**15


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def down(x):
    return Q((x*D)//1, D)


def up(x):
    return -down(-x)


def atan_bounds(n):
    total = sum(Q((-1)**i, (2*i+1) * n**(2*i+1)) for i in range(20))
    return total, total + Q(1, 41*n**41)


l5, h5 = atan_bounds(5)
l239, h239 = atan_bounds(239)
pi0, pi1 = down(16*l5 - 4*h239), up(16*h5 - 4*l239)


def trig(r):
    """Sine and cosine of pi*r using a common Lipschitz remainder."""
    x = pi0*r
    require(0 <= x <= 3, "Taylor range")
    margin = Q(3**32, factorial(32)) + r*(pi1-pi0)
    def bound(j):
        v = sum((-1)**k * x**(2*k+j) / factorial(2*k+j) for k in range(16))
        return down(v-margin), up(v+margin)
    return bound(1), bound(0)


def absolute(interval):
    lo, hi = interval
    require(lo*hi > 0, "absolute value across zero")
    return min(abs(lo),abs(hi)), max(abs(lo),abs(hi))


def difference(a, b):
    return absolute((a[0]-b[1], a[1]-b[0]))


def sqrt_lower(x):
    return Q(isqrt((D*D*x)//1), D)


angles = (2, 12, 20)
sine, cosine = {}, {}
for h in angles:
    sine[h], cosine[h] = trig(Q(h,30))
    require(sine[h][0] > 0 and cosine[h][0] > -1, "angle bounds")

tangents = [Q(0)]
for j in range(1, N):
    s, c = trig(Q(j,2*N))
    require(min(s[0], c[0]) > 0, "tan monotonicity")
    tangents.append(down(s[0]/c[1]))

# Trial bounds in the order C, B, A. Their validity is checked below.
weights = {2: Q(200,100000), 12: Q(2090,100000), 20: Q(735,1000)}
for h in angles:
    sh, ch = sine[h], cosine[h]
    gamma_upper = 2*sh[1]/absolute(ch)[0]
    pole_lower = (1-ch[1])/(2*sh[1]**2)
    sign = 1 if ch[0] > 0 else -1
    for j in angles:
        pole_lower *= (1+cosine[j][0])**2
        if j != h:
            gamma_upper *= (sh[1]+sine[j][1])/difference(sh,sine[j])[0]
            sign *= 1 if sh[0] > sine[j][1] else -1
            pole_lower /= difference(ch,cosine[j])[1]**2
    require(sign == 1, "sign of the direct pole")
    coefficient = down(48*pi0*pole_lower / (gamma_upper*(2+2*ch[1])**2))
    product = Q(1)
    for j in angles:
        for t in tangents:
            u = sqrt_lower(1+(sine[j][0]*t)**2)
            product *= down((u-ch[1])/(u+1))
    require(coefficient > 0 and product > 0, "positive lower bounds")
    require(coefficient**N * product > weights[h]**N, f"failed weight {h}")
    print(f"h={h}: weight > {weights[h]}, checked after raising to power {N}")

# Minimum over real slopes is the 2 by 2 Gram determinant divided by D2.
det0 = sum(weights[i]*weights[j]*difference(cosine[i],cosine[j])[0]**2
           for i in angles for j in angles if i<j)
d2 = sum(weights[i]*(1+cosine[i][1])**2 for i in angles)
limit = Q(58, 1000)
require(det0 > limit*d2, "uniform quadratic lower bound")
print("Lower bound rounded down to 15 decimal places:", down(det0/d2))
print("Three-shell stress weight exceeds 0.058 uniformly in the two-leg slope.")
