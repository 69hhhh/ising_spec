"""Two positive averages if the fourth AB pole were absent."""
from ab_interpolate import *
from math import factorial as fac
# Replace the unknown relative loss by .04 on the boundary.
def series(rows,N=16384,dg=72):
    def around(row,c):
        q=row[:]
        for i in range(1,len(row)):
            for j in range(len(row)-i):q[j+1]+=q[j]*c
        return q
    charts=[]
    for i in range(64):
        t=B(2*i+1)/128
        charts.append((t,[around(row,t) for row in rows]))
    ctx.prec=128
    val=[B(0) for _ in range(dg)]
    for i in range(N):
        t=B.pi()*B(i).union(B(i+1))/N
        v=(t/2).cos()**2
        c,y=charts[min(63,max(0,int(float(v.mid())*64)))]
        a,e=[at(row,v-c) for row in y]
        check(a>0 and e.upper()<B('.0016')*a.lower())
        h=B(675*81)/8*(2*B.pi())*u/den*(1-28*v/(B('5.32729')**2*den))
        t0=(a*h/(1-lam*v).sqrt()).log()
        check(-20<t0 and t0<20)
        for j in range(dg):val[j]+=t0*(j*t).cos()/N
    print('log coefficients',*[v.str(7) for v in val[:6]],flush=True)
    return val
def costs(W,M=32768):
    poles=[z(x*x) for x in (1,u,2*(B.pi()/30).cos())]
    tests=[(24,18),(5,35)]
    t=B('.566')
    # compare N(z0) with t.
    left=[B(0),B(0)]
    A=B('5.32729').union(B('5.33617'))
    v0=B(1)/32
    for i in range(M):
        y=v0+(1-v0)*B(i).union(B(i+1))/M
        x=y*y
        w=(1+y)*(1+u*y)
        q=-(1-y)*(1-u*y)/w
        hh=(1+u)*y/w
        delta=(z0-q)/(1-z0*q)
        r=abs(q)
        L=at(list(reversed(W[1:])),q)*q+W[0]/2
        L+=B(0,'1')*20*r**len(W)/(1-r)
        O=B('.96')*hh.sqrt()*L.exp()
        K=B(15*9)/8*u.sqrt()/A*(1-x)**2/(w*w*(1-q*q).sqrt()*O*prod(d(c,q) for c in poles))
        check(K>=0 or i+2>=M)
        e=abs(delta)
        for j,(a,b) in enumerate(tests):
            wgt=2*y*x**a*(1-x)**b*(B(fac(a+b+1))/(fac(a)*fac(b)))
            term=t*(1-e**2).sqrt()+(-1)**j*e*(1-t**2).sqrt()
            if j==0 and not e.upper()**2<1-t*t:term=B(1)
            left[j]+=term*K*wgt*(1-v0)/M
    # x<1/1024: K <= 10^6 / sqrt(x) by log-weight bound
    for j,(a,b) in enumerate(tests):
        err=B(10**6)*2*B(fac(a+b+1))/(fac(a)*fac(b))*v0**(2*a+1)/(2*a+1)
        left[j]+=err*B(0,'1')
        print('test',a,b,'small tail',err.str(7),'bound',left[j].upper().str(10) if not j else left[j].lower().str(10))
    check(left[0]<B('.592') and left[1]>B('.320'))
    return left
if __name__=='__main__':
    costs(series(polynomials()))



