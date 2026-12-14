"""Short algebra checks for the bounded-energy relative transform."""
from bg_five import L, sub, gcd, inv, prod, mod, r, z, E, B, G, val, chi, check
from flint import arb
from sympy import symbols,rem
def main():
    F,D,N=r(5),r(4),r(8)-B
    a=arb
    check(a("3.9562")<1+val(F)<a("4.4")<2+val(D))
    check(a("4.4")<val(r(3))+a("2.4184"))
    check(1+val(N)<a("4.418") and a("4.4")<val(r(7))+1)
    check(val(B+E)>a("2.61") and 1+2*val(B)<a("4.4"))
    check(val(G)>val(N)>3)
    for j in [1,-1,*chi]:
        check((r(5,j)-z(2*j)-E-z(-2*j))%mod==0)
        check((r(4,j)-z(5*j)-r(2,j)*z(-3*j))%mod==0)
    P=[]
    for j in (7,11):
        d=prod(r(8,j)-r(2,j),inv(N**j%mod))
        if j==7:check(d!=E)
        P=gcd(P,sub(L(j),[d]))
        print("AAN",j,len(P)-1)
    check(P==[E])
    x,t,u,v=symbols('x t u v')
    h=x**3-t*x**2+u*x-v
    check(rem(x**4,h,x).coeff(x,2)==t**2-u)
    check((rem(x**6,h,x).coeff(x,2).subs(u,t**2)+t*(t**3-2*v)).expand()==0)
    check(9*a(2).sqrt()<a("4.418")**2)
    print("PASS")
if __name__=="__main__":main()
