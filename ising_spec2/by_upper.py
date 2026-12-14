"""Upper bound for the fourth degree trace. All energies in units w=2pi.
Run vir8_levels, by_twist and by_test first.
"""
from by_test import *
from twist_cylinder import estimate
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
    K=sum(int(A(l)/10**6<=limit) for p,k,l,u in V)
    need(A(V[K][2])/10**6>limit and A(V[K-1][2])/10**6<limit)
    intervals=[(p,1+int(p>0),A(l)/10**6,A(u)/10**6) for p,k,l,u in V[:K]]
    @lru_cache(None)
    def ang(p,q=0):
        return sum((t.x0*p*j).cos()*(t.x0*q*j).cos()*row for j,row in enumerate(t.polys))
    err=a(0);v=a(0);constant=a(0);n=0
    for i,(p,d,l,h) in enumerate(intervals):
        H=ang(p)
        for j,(q,w0,u,r) in enumerate(intervals):
            if l+u>limit:continue
            n+=1
            P=ang(p,q)
            c=(l+h)/2;b=(u+r)/2
            H-=w0*shift(P,b)
            constant+=d*w0*whole(P,c+b)/2
            err+=d*w0*whole(diff(diff(P)),rng(l+u,h+r)).abs_upper()*(h-l)*(r-u)/8
        v+=d*maxone(H,l,h)
    W=(trace(t.t0,K)+tail(t.t0))*exp(limit*t.t0)
    # positive cubic: ordered triples, use a direct angular average
    D=trace(t.t0)
    F=exp(t.t0*limit)*(D**3)/3
    R=A(0)
    n3=0
    for p,m,l,r in intervals:
        if l+2*e0>limit:break
        for q,d,u,b in intervals:
            if l+u+e0>limit:break
            for k,j,x,y in intervals:
                if l+u+x>limit:break
                n3+=1
                U=m*d*j
                F-=A(U)/3*exp(t.t0*(limit-l-u-x))
                P=sum(ang(p+z*q+z2*k) for z in [1,-1] for z2 in [1,-1])
                R+=A(U)/12*whole(P,rng(l+u+x,r+b+y)).upper()
    need(F>0 and D<a('.027'))
    z=v+constant+err+R+(W+F)*b0
    print("initial",K,n,n3,*(m.str(17) for m in (v,constant,err,R,W*b0,F*b0,z)),flush=True)
    return z

def gates():
    @lru_cache(None)
    def heats(P,n):
        y=a(n)/1000
        need(estimate(y,A(0))<10**14)
        lower=((1+trace(y,upper=False))/(1+a('1e-8')))**P
        upper=(1+trace(y))**P*exp(y*P*a('3.6e-15'))
        return rng(lower,upper)-1
    def U(P,k):
        T=heats(P,k)
        return (T*T)*(1+T*T/2)*exp(A(k)*e2/1000)/(2*P)
    costs=a(0)
    for P,k,b,d in ((16,1030,b1,d1),(64,1540,b2,d2),(2048,1865,b3,A(0))):
        x=U(P,k)
        if P<1024:
            q=exp(a('.3')*(e1-e2))
            y=x-2*q*U(P,k+300)+q*q*U(P,k+600)
            costs+=a('.0008')*exp(a('1.03')*e0)*heats(P,1030)/P
        else:y=A(0)
        costs+=b*x+d*y
        print("gate",P,x.str(9),y.str(9),(b*x+d*y).upper().str(8),flush=True)
    print("total switches",costs.upper().str(13))
    return costs.upper()

def axis():
    tab={}
    for row in (root/"data/by_twist.txt").read_text().splitlines():
        k,j,l,u,m=map(int,row.split())
        tab[k,j]=rng(l,u)/10**30,A(m)/10**30
    V0=sum(c*y for j,k,y,x,c in t.nodes)
    norm=sum(abs(c) for j,k,y,x,c in t.nodes)
    err=a(0);mult=a(0);extra=a(0)
    for j,k,y,x,c in t.nodes:
        v,r=tab[k,j]
        need(0<r<a('2e-8'))
        err+=(-c*v).upper()
        eps=a('3.6e-15')*y+r
        mult+=abs(c)*(a('1.e-5')*eps+15*eps*eps)
        for P in (2,4,8):
            extra+=10*abs(c)*exp(a('.22')*P)*(a('.008')*a('4e-11')**P+r**P)
    total=V0.max(0)*a('3.6e-15')+err+mult
    print("first axis",*(y.str(14) for y in (V0*a('3.6e-15'),err,mult,total)),flush=True)
    need((norm*g1.S).log()<185 and (norm*g1.L).log()<338)
    need((norm*g1.S*g2.S).log()<394 and (norm*g1.L*g2.L).log()<1276)
    need((norm*sum(abs(c)*exp(s*e0*j) for j,c in enumerate(g1.h.coeffs()[:25]))).log()<150)
    extra+=sum(30*(exp(338-a('22.6')*P)+exp(185-a('17.8')*P)+exp(150-a('11.5')*P)) for P in (16,32))
    extra+=sum(30*(exp(1276-a('22.6')*P)+exp(394-a('11.5')*P)) for P in (64,128,256,512,1024))
    print("later axes",extra.str(11),flush=True)
    return total+extra
if __name__=='__main__':
    I=initial();G=gates();B=axis()
    U=I+G+B+a('.012')
    print("upper incl. dyadic tail",U.str(18))
    need(U<a(["1826777.403","1534939.924","1460431.342","1539037.059"][ix]))
