"""Cyclotomic checks for the ABAC intersection and the three-point perimeter."""
from ward_pairs import z,r,S,C,mod,inv,check,val,arb,conj
def sin(k):return -z(15)*S(k)/2%mod
def cos(k):return C(k)/2%mod
B,H,D=r(2),r(3),r(4)
q=[r(j)*z(h)%mod for j,h in zip((1,2,1,3),(5,-3,-21,26))]
def square(q):return q*conj(q)%mod
check(sum(q)%mod==0 and (q[0]+q[1]-D)%mod==0)
check((square(q[0]+q[3])-B*B)%mod==0)
t=val(square(q[0]+q[2])).sqrt()
check(arb(".415")<t<arb(".417"))
I=z(15)
dq=[]
for j,h in [(0,5),(2,9)]:
    a,k=cos(h),sin(h)
    a1=(D-a)*inv(D)%mod
    k1=-a*a1*inv(k)%mod
    v=1-j
    dq.extend([(v*(a1+I*k1))%mod,(v*(1-a1-I*k1))%mod])
U=q[0]+q[3]
dU=dq[0]+dq[3]
du=(dU*conj(U)+U*conj(dU))%mod
W=sum(7*r(j,7)*a**6*b*inv(r(j)**7%mod) for j,a,b in zip((1,2,1,3),q,dq))%mod
check(sum(r(j,7)*z(7*h) for j,h in zip((1,2,1,3),(5,-3,-21,26)))%mod==0)
check(arb("-5.092")<val(du)<arb("-5.090"))
check(val(square(W))>400)
print("other mass",t.str(10),"u'",val(du).str(10),"Ward slope",val(square(W)).sqrt().str(10))
check((du*B*sin(8)*D*sin(9)+2*D*B*sin(14)*B*sin(18))%mod==0)
check((D*sin(5)-B*sin(8))%mod==0)
print("Area identity verified.")
a=val(D)/2
check((a*a+arb(".501")**2).sqrt()<arb("1.305"))
check(a>val(cos(5)) and val(sin(5))==arb(1)/2)
check(((a-val(cos(9)))**2+(val(sin(9))-arb(".501"))**2).sqrt()<arb(".689"))
print("Perimeter from B to C verified.")
