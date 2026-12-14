"""Non-real AAZ: certify S nonzero and the imaginary part of U zero. No unknown charge data."""
from split_check import mass,w
from collections import Counter
a=w.arb
J=mass[8]
sigs={j:w.val(w.r(8,j)) for j in (7,11,13,17,19,23,29)}
def enclosed(r,z,c):
    d=1-c*c
    def mult(p,q):
        u,v=p;x,y=q
        return u*x-d*v*y,u*y+v*x
    def inv(p,l):
        u,v=p
        return u/l,-v/l
    p=J*c-z*r,-J
    q=J*r*c-z,J*r
    def sq(t):return t*t
    pp=sq(J-z*r)+2*J*z*r*(1-c)
    qq=sq(J*r-z)+2*J*z*r*(1-c)
    if not pp>0:return None
    if qq>0:
        b=J*z
        l=(J*r-z)*(J-z*r)+b*(1+r*r)*(1-c)
        g=b*(1-r*r)
        den=pp*qq
        # S=X+Y and U=XY in the Z rest frame
        if r>0:
            S=2*J*c-z*(r+1/r)
            k=S*S
            t=k*r*r/den
            U=l*(1+t)/r-4
            V=g*(1-t)/r
            e=k-2*U
            if 0 not in S and 0 not in ((e-2)*(e-3)-U*U-d*V*V):return 0,7
        x=1-4*r*l/den
        y=4*r*g/den
        def power(v,j):
            v2=mult(v,v)
            v4=mult(v2,v2)
            v3=mult(v,v2)
            if j==7:return mult(v4,v3)
            return mult(mult(v4,v4),v3)
        for j in (7,11):
            coeffs=(7,35,21,1) if j==7 else (11,165,462,330,55,1)
            m,n=a(coeffs[0]),a(0)
            for u in coeffs[1:]:
                m,n=mult((m,n),(x,y))
                m+=u
            b1=power((c,a(1)),j)[1]*(2**(j-1))*sigs[j]
            if 0 not in (mult(power(p,j),(m,n))[1]+b1):return j,0
            if 0 not in (mult(power(q,j),(m,n))[1]-b1*r**j):return j,1
        return None
    regs=[]
    e=mult(q,inv(p,pp))
    regs.append((q,(r*e[0],r*e[1]),(a(2),a(0)),q,a(1),r))
    t0,t1=a(0),a(1)
    for j in range(2,14):
        t0,t1=t1,2*c*t1-t0
        for k,(s,b,u,v,sign,g) in enumerate(regs):
            l,m=mult(s,v)
            h,i=mult(b,u)
            v1=l-h,m-i
            if j in sigs and 0 not in (v1[1]-sign*sigs[j]*t1*g**j):
                return (j,k)
            regs[k]=s,b,v,v1,sign,g
    return None

def exact():
    from rest_check import rec,linear,p,r,root
    from bootstrap import mass as m,plus
    assert w.fmpz(p).is_prime() and pow(root,60,p)==1
    assert all(pow(root,k,p)!=1 for k in (30,20,12))
    X=linear(0)
    def poly(j):
        def ev(v):return sum(int(b)*v**k for k,b in enumerate(rec(j,1).coeffs()))
        f=ev(X*(r(8)**2%p))*r(8)-ev(X)*r(8,j)
        assert f.degree()==j//2
        return f
    h=poly(7).gcd(poly(11))
    roots=[(pow(root,2*i,p)+pow(root,-2*i,p)-2)%p for i in (1,2)]
    assert h.degree()==len(set(roots))==2 and all(not h(k) for k in roots)
    print('mod',p,'gcd',h,'roots',roots)
    z0,z1=a('2.436'),a('2.81')
    # For |q|=1, even the lowest angle in the table of section 56 puts s above 4.
    assert (J-z1)**2+2*J*z0*(1-(a.pi()/15).cos())>4
    for k,l,t in [(1,5,(7,)),(1,25,(4,6)),(2,14,(2,5)),(2,16,(8,))]:
        assert m(8,k)==plus(m(1,l),m(t[0]) if len(t)==1 else plus(*[m(i) for i in t]))
        Y=sum(mass[i] for i in t)
        assert Y>1+z1
        # a + a^{-1} = (Y^2+1-Z^2)/Y and a>1
        assert Y+(1-z1*z1)/Y>a('1.40')+1/a('1.40')
        assert abs(sum(w.val(w.r(i,7)) for i in t))<a('1.43')
        if len(t)>1:
            assert Y+(1-z1*z1)/Y>a('2.69')+1/a('2.69')
        print(k,l,t,Y.str(12))
    assert a('1.40')**7-a('1.43')>9
    assert a('2.69')**7-a('1.43')>1000
    from sympy import symbols,expand,I
    S,u,v=symbols("S u v",real=True)
    U=u+I*v
    ps=[2,S]
    for j in range(2,8):ps.append(expand(S*ps[-1]-U*ps[-2]))
    num=expand(ps[7]-7*ps[5]+14*ps[3]-7*ps[1]).as_real_imag()[1]
    assert expand(num+7*S*v*((S**2-2*u-2)*(S**2-2*u-3)-u**2-v**2))==0
def run(top=60,limit=3000000):
    if not __debug__:raise RuntimeError('Requires asserts')
    exact()
    assert 2*mass[4]-2<a('2.81')
    assert a(2.435546875)<a('2.436') and a(2.8125)>a('2.81')
    cnt=Counter()
    stack=[(((0.,1.),(2.435546875,2.8125),(-1.,1.)),0)]
    cost=0
    depth=0
    while stack:
        box,d=stack.pop()
        cost+=1
        depth=max(depth,d)
        if cost%250000==0:print(cost,depth,box,d,len(stack),flush=True)
        if cost>limit or d>=top:raise ValueError(cost,depth,box,d)
        balls=[a((u+v)/2,(v-u)/2) for u,v in box]
        assert all(ball.contains(a(u)) and ball.contains(a(v)) for (u,v),ball in zip(box,balls))
        val=enclosed(*balls)
        if val:
            cnt[val]+=1
            continue
        i=max(range(3),key=lambda j:(box[j][1]-box[j][0])*(1,.25,1)[j])
        u,v=box[i]
        s=(u+v)/2
        assert u<s<v
        for b in ((u,s),(s,v)):stack.append((box[:i]+(b,)+box[i+1:],d+1))
    assert cost==2*sum(cnt.values())-1
    print(cost,depth,cnt)
    print('PASS. Non-real third component reduced to four real families. No unknown spectra tested.')
if __name__=='__main__':run()
