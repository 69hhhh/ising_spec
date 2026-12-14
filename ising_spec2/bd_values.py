"""BD geometry and nonvanishing at the proposed seventh mass, A = 1."""
from ward_pairs import P, mod, r, z, sub, scale, gcd, chi, val
from flint import arb as A, acb as C, ctx
ctx.prec=192
g=A.pi()/30
B=2*(6*g).cos()
D=B*2*(7*g).cos()
H=B*D
a=B*(3*g).cos()
f=D*(2*g).cos()
k=A(1)/2
delta=f-a
def ck(condition):
    if not condition:
        raise ArithmeticError("BD auxiliary test failed")


def check():
    for m in chi+[1]:
        ck((r(2,m)*z(-3*m)+r(4,m)*z(2*m)-r(7,m))%mod == 0)
        ck((r(2,m)*z(3*m)-r(2,m)*z(-3*m)-z(15*m))%mod == 0)
    ck(0<delta and delta<1 and H>A("3.89"))
    print("H7 and delta:",H.str(16),delta.str(16))
    ck(val(r(7,11))<0 and val(r(2,11))>0)
    print("11th charge at H7 and B:",val(r(7,11)).str(12),val(r(2,11)).str(12))
    h=r(7)
    n=[[P([3])],[h],[h*h%mod,-2*h]]
    for j in range(3,12):
        n.append(sub(scale(n[-1],h),[P([])]+sub(scale(n[-2],h),n[-3])))
    p,q=(sub(n[j],[r(7,j)]) for j in (7,11))
    ck(gcd(p,q)==[P([1])])
    print("AAA: gcd of equations 7 and 11 in the cyclotomic field is 1")
    tprime=-8*a*f/H
    # d/dm of 2 [B7 sin(-7 alpha) + D7 sin(7 beta)].
    der=14*(val(r(2,7))*f*(21*g).cos()-val(r(4,7))*a*(14*g).cos())/(H*k)
    ck(-8<tprime and tprime<-7 and 6<der and der<7)
    print("t derivative and Im Ward derivative:",tprime.str(14),der.str(14))
    for i,j in [(A("2.752"),A("2.618")),(A(2),A("2.998")),(A("3.4"),A("2.618")),
                (A(2),A("3.1")),(A("2.618"),A("2.998"))]:
        norm=((delta+i-j)**2+1).sqrt()/(i+j-H)
        print("slope norm",float(i),float(j),norm.str(12))
        ck(norm<A(".991"))
    q=(delta+A("2")-A("2.618"))
    norm=A("1.001")*(1+q*q).sqrt()/(A("4.618")-A("3.59"))
    ck(norm<1)
    print("unraised at m=3.59",norm.str(12))
    ck(A(1)/2+((delta+A(".618")*(-1))**2+1).sqrt()/2 < (A("4.618")-A("2.4"))/2)
    ck(a<A("1.55") and f<A("2.36"))
    ck((A(".5")**2+A(".8")**2).sqrt()<1 and f-A(".8")<A("1.618"))
    ck(a-A(".8")<1)
    print("crossed A: ABB and ADD verified")


if __name__=='__main__':
    check()
