"""Cyclotomic identities and strip estimates for the two ABD orientations."""
from ward_pairs import z,r,S,C,mod,inv,check,val,arb
from math import prod
def sin(k):return -z(15)*S(k)/2%mod
def cos(k):return C(k)/2%mod
def block(t):
    return prod((sin(t)+sin(k))*inv(sin(t)-sin(k)) for k in (2,10,12) if sin(t)!=sin(k))%mod
def pole(t):
    return 2*sin(t)*inv(cos(t))*block(t)%mod
B,D=r(2),r(4)
vt=(-2*D+2*(B*B-1)**2*inv(D)**3)%mod
check((B*sin(8)**2*vt+2*D*sin(20)*sin(18))%mod==0)
check((2*sin(2)+2*sin(14)-sin(10)-sin(12)-sin(6))%mod==0)
check(((pole(2)*block(14))**2-pole(20)*pole(12)*block(6))%mod==0)
for t in (2,12,20):check(val(pole(t))>0)
for t in (6,14):check(val(block(t))>0)
print("Norm, reference amplitude and first harmonic identities verified.")
for t in (2,12,20):print(t,val(pole(t)).str(12))
b,d=map(val,[B,D])
cm=2+2*b*b-d*d
check(arb("1.452")<cm<arb("1.454"))
check(2-b>arb(".38") and d/2+((b**2+1)/2-d**2/4).sqrt()<arb("1.81"))
check(d**2>4 and d<1+b and val(r(4,7))<0)
x=arb(".051")
t=val(sin(12))
c=val(sin(10))
L=(arb(206)/148).log()
check(L<arb(".331") and 8*c*t*x/(1+x*x)>L)
h=L*(1+x*x)/(4*t)
check(h<arb(".088"))
E=4*h*(x**4/(5*c)+x**6/(1-x*x))
print("log budget",L.str(10),"weighted sum",h.str(10),"error",E.str(10))
check(E<arb("0.00000056"))
check((arb(7)*E/4).sqrt()<arb(".001"))
print("odd projection less than .001 of full norm")

Y=(r(2,7)-z(-56))*inv((B-z(-8))**7%mod)%mod
check(arb("-.407")<val(-z(15)*Y%mod)<arb("-.406"))
u=val(sin(6))
check(16*u**5>1 and h/(2*c)<x)
check(val(pole(12))<206)
print("Minus charge and noncentral zero estimate verified.")

