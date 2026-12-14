"""Check the two-variable reduction, the exceptional directions of both
chiral charges, and the modulus comparison of the AA residue bound."""
from ab_no_pole import p,z,x,y,B,res
from flint import fmpz,arb
from ward_pairs import check, r, z as root, P, mod, ward, gcd, mul, sub, monic, roots

def mixed():
    check(fmpz(p).is_prime() and pow(z,60,p)==1 and all(pow(z,60//k,p)!=1 for k in (2,3,5)))
    h=[]
    for j in (7,11):
        _,H=res(j)
        den=(x*y-1)**2*(y**2-B*B)**(2*j)
        check(not H%den)
        g=H//den
        check(g.degrees()==(4*j-4,4*j-2))
        check(bool(g%(x*y-1)))
        print("j",j,"degrees",g.degrees())
        h.append(g)
    check(h[0].gcd(h[1])==1)
    print("gcd mod",p,"equals 1")
def flip(q):
    a=[]; step=[2+2*(r(2)**2%mod),P([-1])]
    for c in reversed(q):
        a=sub(mul(a,step),[-c])
    return a
def exceptional():
    pol=[]
    for j in (7,11):
        a=ward(1,2,j)
        pol.append(mul(a,flip(a)))
    g=gcd(*pol)
    J=[4,6,8,12,14,16,18,22,24,26]
    # There are additional directions 2,28; the low-mass exceptions
    # at 2 and 4 require the asymmetric result.
    J=sorted(J+[2,28])
    check(J==sorted([i+j for i,j in roots(1,2)]+[30-i-j for i,j in roots(1,2)]))
    f=[P([1])]
    for k in J:
        t=(r(2)+root(k))*(r(2)+root(-k))%mod
        f=mul(f,[-t,P([1])])
    check(g==monic(f))
    print("both orders: common Ward polynomial, degree",len(g)-1,"angles",J)
def bound():
    s=lambda k:(arb.pi()*k/30).sin()
    ratio=lambda k:(s(12)+s(k))/abs(s(12)-s(k))
    upper=2*(arb.pi()*12/30).tan()*ratio(10)*ratio(2)
    check(ratio(8).log()<arb('2.10'))
    check(arb('3.06')<ratio(10).log()<arb('3.07'))
    check(arb('3.68')<ratio(15).log()<arb('3.69'))
    h=ratio(10)/ratio(15)
    check(ratio(10)<ratio(15) and upper<206 and h<arb('.537') and upper*h<111)
    print("unmodified residue",upper)
    print("one extra divisor costs a factor at most",h)
    print("upper with any extra imaginary divisor",upper*h)
if __name__=="__main__":
    mixed(); exceptional(); bound()


