"""Evaluate at the two quadrilaterals. The angles vary in radians."""
from ward_pairs import z,r,S,C,mod,inv,check,val,arb,conj
def sin(k):return -z(15)*S(k)/2%mod
def cos(k):return C(k)/2%mod
def square(p):return p*conj(p)%mod
def deriv(p,h):return (p*conj(h)+h*conj(p))%mod
I=z(15)
B,H,D=r(2),r(3),r(4)
for ids,angles,sm,um,areas in [([1,1,1,4],[-5,-3,9,-30],H,B,[sin(2),D*sin(9),sin(12),B*sin(8)]),
                            ([1,2,1,4],[5,-3,-17,26],D,H,[B*sin(8),D*sin(17),B*sin(14),D*sin(9)])]:
    p,q,k,l=[r(i)*z(h)%mod for i,h in zip(ids,angles)]
    check((p+q+k+l)%mod==0 and (square(p+q)-sm**2)%mod==0 and (square(q+k)-um**2)%mod==0)
    x=val(square(p+k)).sqrt()
    check(0<x<1 or 1<x<val(B))
    dq=I*q%mod
    dk=-I*k*deriv(l,dq)*inv(deriv(l,I*k))%mod
    dl=(-dq-dk)%mod
    check(deriv(l,dl)==0)
    ds=deriv(p+q,dq); du=deriv(q+k,dq+dk)
    check(ds!=0 and du!=0 and (du*areas[0]*areas[1]+ds*areas[2]*areas[3])%mod==0)
    v=sum(r(i,7)*z(7*h) for i,h in zip(ids,angles))%mod
    w=sum(7*r(i,7)*z(6*h)*t*inv(r(i)) for i,h,t in zip(ids,angles,[0,dq,dk,dl]))%mod
    check(v==0 and w!=0)
    print(angles,"t^1/2",x.str(10),"ds",val(ds).str(10),"du",val(du).str(10),"Ward",val(square(w)).sqrt().str(10))
check((arb('.91')-val(cos(13)))**2+(val(sin(13))-arb('.28'))**2<arb('.995')**2)
check((val(D)-arb('.91'))**2+arb('.28')**2<arb('1.53')**2)
print("D leg perimeter at the D pole verified")

