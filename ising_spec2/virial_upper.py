"""Upper bound for the subtracted trace. All energies in units w=2pi.
Run virial_levels.py and virial_test.py first.
"""
from virial_test import *
from twist_cylinder import estimate, getHV, schur, diag, w
ctx.prec=208
V=[tuple(map(int,r.split())) for r in (root/'data/virial_levels.txt').read_text().splitlines()]
need(sum(1+int(p>0) for p,k,l,u in V)==25441 and min(l for p,k,l,u in V[47:])>=129600)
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
    return sum((1+int(p>0))*exp(-y*a(l if upper else u)/10000) for p,k,l,u in V[K:])+(tail(y) if upper else 0)
def mm(p,l,u,q=0,sign=1):
    H=sum((t.x0*p*j).cos()*(t.x0*q*j).cos()*row for j,row in enumerate(t.polys))
    def D(F):
        return -t.t0*F-t.dt*X*F.derivative()
    H*=sign
    h=D(H);v=D(h)
    mx=a('-1e12')
    for j in range(l,u):
        E=rng(j,j+1)/10000
        e=E.mid()
        y=E-e
        val=exp(t.t0*(t.s0-e))*(H(t.z(e))+y*h(t.z(e)))
        val+=exp(t.t0*(t.s0-E))*y*y*shifted(v,t.z(E))/2
        mx=mx.max(val)
    return mx.upper()
def initial():
    low=sum((1+int(p>0))*mm(p,l,u) for p,k,l,u in V[:47])
    pair=sum((1+int(p>0))*(1+int(q>0))*mm(p,l+d,u+e,q,-1)*(1+int(i!=j))
             for i,(p,k,l,u) in enumerate(V[:7]) for j,(q,k1,d,e) in enumerate(V[:i+1]))/2
    x,y=[trace(r,47)*exp(12*r) for r in (t.t0,a(4))]
    total=low+pair+b0*x+d0*y
    print("initial",*(v.str(13) for v in (low,pair,x,y,total)),flush=True)
    return total
def gates():
    def U(P,y):
        need(estimate(y,A(0))<10**12)
        lower=((1+trace(y,upper=False))/(1+a('1e-10')))**P
        upper=(1+trace(y))**P*exp(y*P*a('3.6e-15'))
        # S_y(Pw)<=S_y(w)^P
        return ((rng(lower,upper)-1)*exp(y*e2/2))**2/(2*P)
    costs=a(0)
    for P,k,b,d in ((16,'1.25',b1,d1),(64,'1.50',b2,d2),(1024,'1.75',b3,A(0))):
        x=U(P,a(k))
        if P<1024:
            q=exp(a('.3')*(e1-e2))
            y=x-2*q*U(P,a(k)+a('.3'))+q*q*U(P,a(k)+a('.6'))
        else:y=A(0)
        costs+=b*x+d*y
        print("gate",P,x.str(9),y.str(9),(b*x+d*y).upper().str(8),flush=True)
    return costs.upper()
def axis():
    sm=[[a(v)/10**22 for v in l.split()] for l in (ref/"tmp/twist_small.txt").read_text().splitlines()]
    need(len(sm)==16 and all(len(row)==3 and max(row)<a('1.1e-11') for row in sm))
    V0=sum(c*y for j,k,y,x,c in t.nodes)
    norm=sum(abs(c) for j,k,y,x,c in t.nodes)
    err=a(0);mult=a(0)
    for j,k,y,x,c in t.nodes:
        D2=y*y+x*x
        g=9*(D2.sqrt()/w)**(A(15)/8)
        gf=float(g)
        need(abs(g-A(gf))<a('1.e-14') and 0<g<9)
        H,V=getHV(12,0,20,gf)
        E=diag(H)[0]
        e0=(a(7)-a('1.5')*g).min(A(float(diag(H-schur(12,0,20,7,gf))[0][0]))-a('.000502'))
        delta=A(float(E[1]))+a('.000001')-e0
        r=sm[j][k]
        lo=2*exp(-w*w*y/D2*delta)-r
        need(lo<r)
        err+=(-c*rng(lo,r)).upper()
        mult+=abs(c)*(a('3.6e-15')*y+r)
    need(exp(a('.0082'))-1<a('.0083') and (exp(a('.0164'))-1)**2<a('.00028'))
    total=V0.max(0)*a('3.6e-15')+err+a('.00028')*mult+norm*a('2e-21')
    print('axis one',*(v.str(11) for v in (V0*a('3.6e-15'),err,mult,total)),flush=True)
    extra=sum(norm*5*exp(a('.0328')*P)*(a('.008')*a('4e-11')**P+a('1.1e-11')**P)
              for P in (2,4,8))
    extra+=sum(20*(exp(350-a('22.7')*P)+exp(170-a('13.5')*P)) for P in (16,32))
    extra+=sum(20*(exp(1350-a('22.7')*P)+exp(365-a('13.5')*P)) for P in (64,128,256,512))
    print('axis extra',extra.str(11),flush=True)
    return total+extra
if __name__=='__main__':
    I=initial();G=gates();B=axis()
    need(I<a('6565.878') and G<a('.293') and B<a('.143'))
    U=I+G+B+a('1e-6')
    print("upper incl. dyadic tail",U.str(14))


