"""Upper bound for the subtracted trace. All energies in units w=2pi.
Run vir8_levels, vir8_twist and vir8_test first.
"""
from vir8_test import *
from twist_cylinder import estimate, getHV, schur, diag, w
ctx.prec=208
V=[tuple(map(int,r.split())) for r in (root/'data/vir8_levels.txt').read_text().splitlines()]
need(sum(1+int(p>0) for p,k,l,u in V)==70609 and min(l for p,k,l,u in V[107:])>=15300000)
def tail(y):
    u=a(0)
    for start in [1,2]:
        b=[1]+[0]*80
        for k in range(start,81,2):
            for _ in range(2):
                for j in range(80,k-1,-1):
                    b[j]+=b[j-k]
        u+=sum(b[j]*exp(-y*(a('.93')*j/2-a('2.51'))) for j in range(42,81,2))
    return u+2*exp(1/a('.2').sinh()+y*a('2.51')-40*(a('.93')*y-a('.4')))
def trace(y,K=0,upper=True):
    return sum((1+int(p>0))*exp(-y*a(l if upper else u)/1000000) for p,k,l,u in V[K:])+(tail(y) if upper else 0)

def diff(H):
    return -t.t0*H-t.dt*X*H.derivative()
def whole(H,s):
    return exp(t.t0*(t.s0-s))*shifted(H,t.z(s))
def shift(H,s):
    return exp(-t.t0*s)*H(X*exp(-t.dt*s))
def maxone(H,l,h):
    # Upper Taylor bounds on subintervals, with a linear term and curvature.
    D=diff(H);B=diff(D)
    m=whole(H,l).max(whole(H,h))
    todo=[(l,h)]
    while todo:
        x,y=todo.pop()
        J=rng(x,y);v=J.mid()
        d=whole(D,J)
        if d>0:
            m=m.max(whole(H,y));continue
        if d<0:
            m=m.max(whole(H,x));continue
        c=whole(H,v)
        m=m.max(c)
        val=c+whole(D,v).abs_upper()*J.rad()+whole(B,J).abs_upper()*J.rad()*J.rad()/2
        if val<m+a('1e-8'):
            m=m.max(val)
        else:
            need(y-x>a('1e-10'))
            todo.extend([(x,v),(v,y)])
    return m.upper()
def initial():
    intervals=[(p,1+int(p>0),A(l)/10**6,A(u)/10**6) for p,k,l,u in V[:107]]
    @lru_cache(None)
    def ang(p,q=0):
        return sum((t.x0*p*j).cos()*(t.x0*q*j).cos()*row for j,row in enumerate(t.polys))
    err=a(0);v=a(0);constant=a(0);n=0
    for i,(p,d,l,h) in enumerate(intervals):
        H=ang(p)
        for j,(q,w0,u,r) in enumerate(intervals):
            if l+u>a('15.3'):continue
            n+=1
            P=ang(p,q)
            c=(l+h)/2;b=(u+r)/2
            H-=w0*shift(P,b)
            constant+=d*w0*whole(P,c+b)/2
            err+=d*w0*whole(diff(diff(P)),rng(l+u,h+r)).abs_upper()*(h-l)*(r-u)/8
        v+=d*maxone(H,l,h)
    W=trace(t.t0,107)*exp(a('15.3')*t.t0)
    z=v+constant+err+W*b0
    print("initial",n,*(m.str(16) for m in (v,constant,err,W,W*b0,z)),flush=True)
    return z

def gates():
    def U(P,y):
        need(estimate(y,A(0))<10**12)
        lower=((1+trace(y,upper=False))/(1+a('1e-10')))**P
        upper=(1+trace(y))**P*exp(y*P*a('3.6e-15'))
        # S_y(Pw)<=S_y(w)^P
        return ((rng(lower,upper)-1)*exp(y*e2/2))**2/(2*P)
    costs=a(0)
    for P,k,b,d in ((16,'1.25',b1,d1),(64,'1.50',b2,d2),(2048,'1.75',b3,A(0))):
        x=U(P,a(k))
        if P<1024:
            q=exp(a('.3')*(e1-e2))
            y=x-2*q*U(P,a(k)+a('.3'))+q*q*U(P,a(k)+a('.6'))
        else:y=A(0)
        costs+=b*x+d*y
        print("gate",P,x.str(9),y.str(9),(b*x+d*y).upper().str(8),flush=True)
    return costs.upper()

def axis():
    tab={}
    for row in (root/"data/vir8_twist.txt").read_text().splitlines():
        k,j,l,u,m=map(int,row.split())
        tab[k,j]=rng(l,u)/10**28,A(m)/10**28
    V0=sum(c*y for j,k,y,x,c in t.nodes)
    norm=sum(abs(c) for j,k,y,x,c in t.nodes)
    err=a(0);mult=a(0);extra=a(0)
    for j,k,y,x,c in t.nodes:
        v,r=tab[k,j]
        need(0<r<a('3.4e-10'))
        err+=(-c*v).upper()
        mult+=abs(c)*(a('3.6e-15')*y+r)
        for P in (2,4,8):
            extra+=5*abs(c)*exp(a('.0328')*P)*(a('.008')*a('4e-11')**P+r**P)
    total=V0.max(0)*a('3.6e-15')+err+a('.00028')*mult+norm*a('2e-18')
    print("first axis",*(y.str(11) for y in (V0*a('3.6e-15'),err,mult,total)),flush=True)
    extra+=sum(20*(exp(350-a('22.7')*P)+exp(178-a('12.7')*P)) for P in (16,32))
    extra+=sum(20*(exp(1350-a('22.7')*P)+exp(375-a('12.7')*P)) for P in (64,128,256,512,1024))
    print("later axes",extra.str(11),flush=True)
    return total+extra
if __name__=='__main__':
    I=initial();G=gates();B=axis()
    U=I+G+B+a('.0001')
    print("upper incl. dyadic tail",U.str(16))
    need(I<a("70482.46736") and G<a(".2972") and B<a(".09978") and U<a("70482.865"))
