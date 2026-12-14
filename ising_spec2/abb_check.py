"""Two residual systems and scalar margins for the AB -> B forward pole."""
from flint import nmod_poly, fmpz, arb, acb, ctx
def check(q):
    if not q:raise ValueError("ABB comparison failed")
p=1000081
z=860013
check(fmpz(p).is_prime() and pow(z,60,p)==1 and all(pow(z,k,p)!=1 for k in (12,20,30)))
def r(j):return (pow(z,j*6,p)+pow(z,-j*6,p))%p
v=nmod_poly([0,1],p)
h=2*r(1)%p
powers=[3+0*v,h+0*v,h*h-2*h*v]
for k in range(3,12):
    powers.append(h*powers[-1]-h*v*powers[-2]+v*powers[-3])
a,b=[powers[k]-2*r(k) for k in (7,11)]
check(a.degree()==3 and b.degree()==5 and a.gcd(b).degree()==0)
print("p7,p11 mod",p,a,b,"gcd 1")
ctx.prec=160
g=arb.pi()/30
B=2*(6*g).cos()
q=2*(7*6*g).cos()
x=acb(0,-18*g).exp()
Y=(q-x**7)/(B-x)**7
m2=1+B**2-2*B*(18*g).cos()
check(arb("4.617")<m2<arb("4.619") and arb(".0032")<abs(Y.imag)<arb(".0033"))
print("opposite square and charge",m2.str(10),Y.str(10))
d=arb(".65")
a0=(2-B+d)**2-d*d
a1=a0-1+d/B
check(a1>arb(".041") and a0>a1)
check(arb("2.75")>B+arb("1.10") and B+arb("1.753")>arb("3.30"))
check((2-B/2)**2-(B**2/4+arb(1)/2)>arb(".26"))
print("JLD lower bounds",a0.str(10),a1.str(10))
print("ABB angle check passed.")
