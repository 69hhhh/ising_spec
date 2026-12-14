from ab_no_pole import *
B=r(2)
for k,i in [(2,2),(4,2),(4,1)]:
 x=z(-k);T=B-x;U=B-inv(x)
 if i==2:a=D(T,1-B*x)
 else:
    a=next(z(j) for j in range(60) if (U*z(j)**2-T*U*z(j)+T)%mod==0)
 m=r(i);b=T-a
 def diff(dx,dy):
    dT=-dx-B*dy;dU=(inv(x)**2*dx+B*dy)%mod
    da=D(-dU-D(m*m*dT,b*b),inv(a)**2-D(m*m,b*b))
    db=dT-da
    return [(dx*x**(s-1)+r(2,s)*dy+da*a**(s-1)+db*D(r(i,s)*b**(s-1),m**s))%mod for s in chi]
 g=diff(1,0);h=diff(0,1)
 print(k,i,'unit a,b',next((j for j in range(60) if (a-z(j))%mod==0),None),next((j for j in range(60) if (b-B*z(j))%mod==0),None),flush=True)
 print('rank',[(chi[j],chi[l]) for j,l in combinations(range(7),2) if (g[j]*h[l]-h[j]*g[l])%mod!=0][:3],flush=True)
 print([(val((u*conj(u))%mod),val((v*conj(v))%mod)) for u,v in zip(g,h)][:2],flush=True)

