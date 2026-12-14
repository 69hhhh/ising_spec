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
hs=[[],[]]
for s in [7,11]:
 for j,t in enumerate(res(s)):
    print(s,j,t.total_degree(),t.degrees(),flush=True)
    print([int(t(0,pow(z,k,p))) for k in (2,4)])
    for f in [x*y-1,B+y,B-y,B+x,B-x]:
        n=0
        while not t%f:t=t//f;n+=1
        print(f,n,end=';')
    print('reduced',t.total_degree())
    hs[j].append(t)
for a in hs:
 for b in hs:
    g=a[0].gcd(b[1]);print(g.total_degree(),str(g)[:300])



