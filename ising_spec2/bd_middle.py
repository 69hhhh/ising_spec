"""Strict corner bounds in five_graph.tex. Variables in units of the first mass."""
from flint import arb as R, ctx
ctx.prec = 160
gamma = R.pi()/30
B = 2*(6*gamma).cos()
D = B*2*(7*gamma).cos()
H = B*D
delta = (D**2-B**2)/H


def require(test):
    if not test:
        raise ArithmeticError("Failed strict interval test")


def ratio(h, m):
    return 1+R("1.001")*(m-h)/(R("4.618")-m)


b,c,d,e,g = map(R,["2","2.618","2.752","2.998","3.06"])
h0,h1,h2,x0 = map(R,["3.50","3.63","3.70","3.59"])
split = R("1.28")
def evaluate(h,r):
    E = (h-R(".618")-(delta-R(".618"))*r)/2
    return E,h-E,r/2


def rectangle(ends, r_ends, ij, minimum):
    lower = R(100)
    for h in ends:
        for r in r_ends(h):
            E,F,K = evaluate(h,r)
            require(E>1 and E**2+K**2 < 4 and F>2 and F**2+K**2 < (1+B)**2)
            i,j = ij
            require(i>E and j>F)
            lower = min(lower,(i-E)*(j-F)-K**2)
    print([float(h) for h in ends],tuple(map(float,ij)),lower.str(13))
    require(lower>R(minimum))


def full(h):
    return ratio(h,x0),ratio(h,H)


def check():
    for pair,lo in [((d,c),".005"),((c,d),".128"),((b,g),".011")]:
        rectangle([h0,h2],full,pair,lo)
    rectangle([h0,h2],lambda h:[ratio(h,x0)],(b,c),".003")
    rectangle([h1,h2],full,(b,e),".002")
    rectangle([h0,h1],lambda h:(ratio(h,x0),split),(b,e),".054")
    for h in (h0,h1):
        require(ratio(h,x0)<split and ratio(h,H)>split)
        for r in [split,ratio(h,H)]:
            E,F,K=evaluate(h,r)
            require(R("1.27")<E and E<R("1.40"))
            require(K<R(".79"))  # K >= 0.64 exactly since r >= 1.28
            require(R(".69")<h-2*E and h-2*E<R(".99"))
            require(F>R("2.1") and F<R("2.30"))
    print("five-variable subregion: verified")


if __name__=="__main__":
    check()

