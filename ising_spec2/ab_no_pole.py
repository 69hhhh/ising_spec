"""Mixed two-variable resultants, reductions in F_p[x,y] and exact
checks that the on-shell test does not vanish at the two queried angles.
"""
from ward_pairs import check,r,z as root,conj,inv as inverse,mod,val
from flint import fmpz
from flint import nmod_mpoly_ctx
p=1000081;z=860013
B=(pow(z,6,p)+pow(z,-6,p))%p
ctx=nmod_mpoly_ctx.get(('x','y'),p)
x,y=ctx.gens();one=ctx.constant(1);zero=ctx.constant(0)
def quad(s,sg,ii):
    # returns scalar coefficients increasing, leading multiplier U^{2s}.
    q=(pow(z,6*s,p)+pow(z,-6*s,p))%p
    m=[0,1,B][ii];j=1 if ii==1 else q*pow(m,-s,p)%p
    T=B+sg*x;U=B+sg*y
    a=T*U+1-m*m;b=T*U
    def mul(u,v):
        x,y=u;r,t=v
        return x*r-b*y*t,x*t+y*r+a*y*t
    def power(u):
        v=(one,zero)
        for k in range(s):v=mul(v,u)
        return v
    h=power((zero,one));g=power((T*U,-one))
    r=sg*(h[0]+j*g[0]-q*U**s);t=sg*(h[1]+j*g[1])
    if ii==1:
        assert not t
        return [-r,U**s]
    return [r*r+t*(a*r+b*t),-(2*r+a*t)*U**s,U**(2*s)]
def res(s):
    a,b,c=quad(s,1,2)
    e,f,g=quad(s,-1,2)
    m,n=quad(s,-1,1)
    AA=a*n*n-b*m*n+c*m*m
    AB=(c*e-a*g)**2-(c*f-b*g)*(b*e-a*f)
    return AA,AB
def audit():
    check(fmpz(p).is_prime())
    check(pow(z,60,p)==1 and all(pow(z,60//j,p)!=1 for j in [2,3,5]))
    print("modulus, root, B",p,z,B)
    U=x*y-1
    R=[]
    for s in (7,11):
        A,H=res(s)
        check(A.degrees()[0]==2*s-1 and H.degrees()[0]==4*s-2)
        check(H%(U**2)==0)
        G=A*(H//(U**2))
        check(G.degrees()[0]==6*s-5)
        check(bool(G%U))
        print("spin",s,"degrees",G.degrees(),"values at (0,z^k)",[int(G(0,pow(z,k,p))) for k in (2,4)])
        check(all(G(0,pow(z,k,p)) for k in (2,4)))
        R.append(G)
    L=R[0].gcd(R[1])
    print('modular gcd degrees',L.degrees())
    check(L.degrees()[0]==0)
    M=r(2);q=r(2,7)
    for k in (2,4):
        a=root(-k)
        s=(M+a)*(M+root(k))%mod
        d=(M-a)*(M-root(k))%mod
        v=inverse(s)
        F=(q+a**7)*inverse((M+a)**7%mod)%mod
        check((F-conj(F))%mod!=0)
        check((F-(1-7*v+14*v*v-7*v**3))%mod!=0)
        check(4<val(s)<val((M+1)**2) and 0<val(d)<1)
        print("angle",k,"s+, s-, imaginary normalized charge",val(s),val(d),val((F-conj(F))*inverse(2*root(15))%mod))
    print("PASS: no common divisor involving x, both exceptional vertical lines excluded.")
if __name__=="__main__":audit()
