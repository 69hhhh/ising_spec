from flint import acb,arb,ctx
from bg_reverse import B,G,r,g,check
from bg_reverse import box as _oldbox
C=2*r.cos()
D=g-1
J=arb("4.418")
d=B+G
gp=arb("3.9562")
boxes=[(890,120),(830,150),(780,175),(720,200),(670,225),(610,250),
       (540,275),(470,300),(390,325),(290,350),(140,375),(80,380)]

def test(x,u,R,vertical=False):
    y=x+arb(".27")*u
    a=(7-6*u)*r
    z=acb(y,a)
    A=(D*x.cosh()+z.cosh())*R
    p=(D*x.sinh()+z.sinh())*R
    t=(D*D+1+2*D*acb(arb(".27")*u,a).cosh())*R*R
    if vertical:
        z=acb(x,2*r*u)
        A=R*G*z.cosh()
        p=R*G*z.sinh()
        t=(R*G)**2
    m=(B*B+2*B*A+t).sqrt()
    E=((m+(B*B-t)/m)/2).real
    F=((m-(B*B-t)/m)/2).real
    K=(B*p/m).imag
    gp=arb("3.9562") if m.real>2 else g
    if not (m.real>gp-2 and E<2 and F<gp and (2-E)*(gp-F)-K*K>arb(".0001")):return False
    return True

def jld(x,u,i,j):
    y=x+arb(".27")*u
    a=(7-6*u)*r
    ar=D*x.cosh()+y.cosh()*a.cos()
    pr=D*x.sinh()+y.sinh()*a.cos()
    tr=D*D+1+2*D*(arb(".27")*u).cosh()*a.cos()
    L=(i+B-j)/2
    v0=-L*y.tanh()
    v1=-D*(arb(".27")*u).sinh()/y.cosh()
    v=v0+v1
    return (-tr-2*pr*v1+j*v1*v1/(B-L)<0 and
            i*(j-B)-tr-2*L*ar-2*pr*v+j*v*v/(B-L)>arb(".03"))

def split(lo,hi):
    return arb(lo+hi,hi-lo)/2000000

def verify_path():
    def visit(a,b,c,d0,e,f,lev=0):
        check(lev<64)
        x=split(a,b);u=split(c,d0);R=split(e,f)
        if test(x,u,R,vertical):return 1,lev
        X=b-a;Y=(d0-c)/2;Z=(f-e)*3
        if X>=Y and X>=Z:
            m=(a+b)//2
            P=visit(a,m,c,d0,e,f,lev+1)
            Q=visit(m,b,c,d0,e,f,lev+1)
        elif Y>=Z:
            m=(c+d0)//2
            P=visit(a,b,c,m,e,f,lev+1)
            Q=visit(a,b,m,d0,e,f,lev+1)
        else:
            m=(e+f)//2
            P=visit(a,b,c,d0,e,m,lev+1)
            Q=visit(a,b,c,d0,m,f,lev+1)
        return P[0]+Q[0]+1,max(P[1],Q[1])
    vertical=True
    print("start",*visit(720000,890000,0,1000000,0,1000000),flush=True)
    vertical=False
    print("path",*visit(720000,890000,0,1000000,0,1000000),flush=True)
    for n in range(720,890):
        x=split(n*1000,(n+1)*1000)
        check(jld(x,arb(1),g,J))
        for k in range(200):
            check(jld(x,split(k*5000,(k+1)*5000),g,d))
    print("JLD pass",flush=True)

verify_path()

