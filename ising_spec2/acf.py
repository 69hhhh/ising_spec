"""Two-variable divisors for the AC pole and the two ACF triangles."""
from ward_pairs import check, z as zeta, C as pair, mod, r, val, inv
from flint import fmpz,nmod_mpoly_ctx,arb as A
p=1000081;z=860013
C=(z+pow(z,-1,p))%p
ctx=nmod_mpoly_ctx.get(('x','y'),p)
x,y=ctx.gens();one=ctx.constant(1);zero=ctx.constant(0)
def quad(j,sg):
    q=(pow(z,j,p)+pow(z,-j,p))%p
    T=C+sg*x;U=C+sg*y
    a=T*U+1-C*C;b=T*U
    def mul(u,v):
        x,y=u;r,t=v
        return x*r-b*y*t,x*t+y*r+a*y*t
    def power(u):
        v=(one,zero)
        for k in range(j):v=mul(v,u)
        return v
    h=power((zero,one));g=power((T*U,-one))
    f=q*pow(C,-j,p)%p
    l=sg*(h[0]+f*g[0]-q*U**j)
    k=sg*(h[1]+f*g[1])
    return [l*l+k*(a*l+b*k),-(2*l+a*k)*U**j,U**(2*j)]
def test():
    check(fmpz(p).is_prime() and pow(z,60,p)==1 and all(pow(z,60//j,p)!=1 for j in [2,3,5]))
    L=[]
    for j in (7,11):
        a,b,c=quad(j,1)
        e,f,g=quad(j,-1)
        D=(c*e-a*g)**2-(c*f-b*g)*(b*e-a*f)
        U=x*y-1
        check(not D%(U**2))
        G=D//U**2
        check(G.degrees()[0]==4*j-4 and bool(G%U))
        check(G(0,pow(z,3,p)) and not G(pow(z,-3,p),pow(z,3,p)))
        print(j,G.degrees(),G(0,pow(z,3,p)))
        L.append(G)
    d=L[0].gcd(L[1])
    print('gcd bidegree',d.degrees())
    check(d.degrees()[0]==0)
    c=r(3);b=r(2);m=r(5)
    check((m-c*zeta(-1)-zeta(2))%mod==0)
    check((m*zeta(1)-c-zeta(3))%mod==0)
    check((m*(zeta(2)-zeta(-2))-c*(zeta(3)-zeta(-3)))%mod==0)
    for sg in (1,-1):
        T=c+sg*zeta(-3);U=c+sg*zeta(3)
        s=T*U%mod
        if sg==1:check(s==m*m%mod)
        else:check(1<val(s)<val(b*b))
        q=r(3,7)+sg*zeta(-21)
        for i in (1,2):
            Y=r(i)
            # u^2-(s+1-Y^2)u+s=0, target q U^7
            a=(s+1-Y*Y)%mod
            def power(l,k):
                v,w=1,0
                for _ in range(7):
                    v,w=(l*v-s*k*w)%mod,(l*w+k*v+a*k*w)%mod
                return v,w
            l1,k1=power(zeta(0)*0,zeta(0))
            l2,k2=power(s,-zeta(0))
            v=r(i,7)*inv(Y**7%mod)%mod
            l=(l1+v*l2-q*U**7)%mod
            k=(k1+v*k2)%mod
            check(bool((l*l+k*(a*l+s*k))%mod))
    check(val(r(5,11))<0 and val(r(2,11))>0)
    print('both signs: AA, AB nonzero')
    gam=A.pi()/30
    C0=val(c);F0=val(m);d=1+C0
    check(d>F0 and d<3 and F0-C0<1 and F0-1<C0)
    # In the two triangles take the vector directed along q_C.
    for i in (1,3):
        mx=A(0)
        for h in range(1000):
            th=gam*(1+int(i==1))*A(h).union(A(h+1))/1000
            if i==3:
                c_len=C0
                ct=C0*th.cos()
            else:
                ct=F0-th.cos()
                c_len=(F0*F0+1-2*F0*th.cos()).sqrt()
            b=c_len-A('1.49')
            dist=(F0*F0+A('1.49')**2-2*F0*A('1.49')*ct/c_len).sqrt()
            mx=mx.max(dist)
            check(0<b<2-d/2 and A('1.49')<d/2 and dist<d/2)
        print('triangle',i,'maximal upper',mx.upper().str(10))
if __name__=='__main__':test()

