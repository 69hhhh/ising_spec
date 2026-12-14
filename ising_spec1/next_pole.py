"""Checks for the fourth possible mixed pole. Requires tmp/fusion_gram.json."""
from fusion_bounds import (A,Mat,check,mag,rng,pi,phi,show,matrix,cert,spins)
from mixed_poles import bernstein,f,g,Y,R

def root():
    k0,k1=R('.0212850'),R('.02128745')
    for v,sign in [('2.396',-1),('2.409',1)]:
        z=[sign*t for k in (k0,k1) for t in bernstein((f+k*g).subs(Y,R(v)**2), R('1.6083')**2,R('1.6213')**2)]
        print('D root test',v,'sign',sign,'signed Bernstein min',float(min(z)))
        check(min(z)>(4 if sign<0 else 6))
    for u in [A('1.6083'),A('1.6213')]:
        for v in [A('2.396'),A('2.409')]:
            check(v*v>u*u+1)
            x=((1+v**2-u**2)/(2*v)).acos()-pi/6
            y=((u**2+v**2-1)/(2*u*v)).acos()-pi/10
            check(abs(x)<A('.019') and abs(y)<A('.009'))
    for s in spins:
        check(abs(1/(s*(pi/10+rng('-.009','.009'))).sin())<A(30))
def centered(r):
    return rng(-A(r),A(r))
def shrink():
    # Direct mean-value test of the normalized charge ratios, using logarithms.
    x0,y0=pi/6,pi/10
    check(-(1-A('.000055')).log()<A('.000056') and -(1-A('.0024')).log()<A('.00241'))
    def derivative(s,x,y):
        return s*((s*x).cot()-x.cot()), s*(y.cot()-(s*y).cot())
    # For the first step subdivide, to avoid overestimation of near-extrema.
    def keep(x,y):
        for s in [7,11]:
            a,b=derivative(s,x0+x.union(A(0)),y0+y.union(A(0)))
            check(a.is_finite() and b.is_finite())
            change=a*x+b*y
            if abs(change)>A('.00241' if s!=7 else '.000056'):return False
        return True
    r,s=A('.019'),A('.009')
    for count in range(6):
        m=40;U=V=A(0);total=0
        for i in range(-m,m):
            x=r*rng(i,i+1)/m
            for j in range(-m,m):
                y=s*rng(j,j+1)/m
                if keep(x,y):
                    total+=1
                    U=max(U,mag(x));V=max(V,mag(y))
        r,s=U,V
        print("angle comparison",count,total,show(r),show(s))
        check(total>0)
    check(r<A('.00008') and s<A('.000003'))
def local():
    x=A('.00008');y=A('.000003')
    f=cert('C',x,y,(pi/6,pi/10))
    for k in range(9):
        a,_,_=f(rng(-x,x),rng(-y,y),k>=7)
        x=min(mag(a[0]),x);y=min(mag(a[1]),y)
        if k in (0,1,6,8):print("D step",k+1,show(x),show(y))
    al=pi/6+rng(-x,x);be=pi/10+rng(-y,y)
    du=mag(al.sin()/be.sin()-phi)
    dv=mag((al+be).sin()/be.sin()-2*phi*(7*pi/30).cos())
    print("D errors",show(du),show(dv))
    check(x<A('7.68e-11') and y<A('9.54e-11'))
    check(du<A('7e-10') and dv<A('1.09e-9'))
def slope(s,c):
    # T_s'(c) = s U_{s-1}(c)
    if s==1:return A(1)
    a=A(1);b=2*c
    for i in range(1,s-1):a,b=b,2*c*b-a
    return s*b
def unique():
    x=pi/6+centered('1e-8')
    y=pi/10+centered('1e-8')
    u=x.sin()/y.sin()
    d=(u/2).acos()
    def jac(s):
        t=(s*d).tan()/(2*d.sin())
        return [s*((s*x).cot()-t*x.cos()/y.sin()),s*(-(s*y).cot()+t*u*y.cot())]
    da=Mat([jac(i) for i in [7,11]]).det()
    print("AD determinant",show(da))
    check(da>3671)
    v=[(pi/5).cos(),(2*pi/5).cos(),A(1),A(1)/2]
    L=Mat([[slope(s,c)+s*s*(s*s-1)*centered('1e-8')/3 for c in v] for s in [1,7,11,29]])
    dc=L.det()
    print('CD determinant',show(dc))
    check(dc>299000)
if __name__=='__main__':
    root()
    shrink()
    matrix()
    local()
    unique()
    print("All fourth pole and uniqueness checks passed.")



