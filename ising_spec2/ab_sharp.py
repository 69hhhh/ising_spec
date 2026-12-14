"""Pointwise weight and missing-C test."""
from ab_bound import *
def logs_for(rows,points,N=8192):
    import time
    # Taylor shift about exact dyadic centers before interval evaluation
    tstart=time.monotonic()
    def around(row,c):
        q=row[:]
        for i in range(1,len(row)):
            for j in range(len(row)-i):
                q[j+1]+=q[j]*c
        return q
    groups=64
    charts=[]
    for k in range(groups):
        c=B(2*k+1)/(2*groups)
        charts.append((c,[around(row,c) for row in rows]))
    print('Polynomial charts ready',round(time.monotonic()-tstart,2),flush=True)
    ctx.prec=144

    values=[B(0) for point in points]
    emax=B(0)
    for i in range(N):
        t=B.pi()*B(i).union(B(i+1))/N
        v=(t/2).cos()**2
        j=min(groups-1,max(0,int(float(v.mid())*groups)))
        c,rr=charts[j]
        y,err=[at(row,v-c) for row in rr]
        if not y>0:raise ValueError(('Y',i,y))
        e=(err.upper()/y.lower()).sqrt()
        if not e<B('.04'): raise ValueError(('error',i,e,y,err))
        emax=max(emax,e.upper())
        cosine=t.cos()
        h=B(675*81)/8*(2*B.pi())*u/den*(1-28*v/(B('5.32729')**2*den))
        h/= (1-lam*v).sqrt()
        loghy=(h*y).log()+B(0).union(2*(1-(err.upper()/y.lower()+B('1e-14')).sqrt()).log())
        for j,z in enumerate(points):
            values[j]+=(1-z**2)/(1+z**2-2*z*cosine)*loghy/N
    print('Cells',N,'maximum relative error at most',emax.str(9))
    # exact Poisson average of log cos(t/2)
    check(emax<B('.03801'))
    logs=[value+((1+z)/2).log() for value,z in zip(values,points)]
    return logs
def exclude():
    check(T*r>B('.00000148'))
    rows=polynomials()
    ell=logs_for(rows,[z0])[0]
    def blaschke(m):
        y=(1-m*m/den).sqrt()
        z=(1-y)/(1+y)
        return (z-z0)/(1-z*z0)
    bound=z0/(blaschke(1)*blaschke(u)*((1-z0*z0)*ell.exp()).sqrt())
    print('Poisson log mean >=',ell.lower().str(10))
    print('Upper if both higher poles are absent',bound.upper().str(10))
    check(ell>B('8.9535') and bound<B('.06155'))
    rc=2*(B.pi()/30).cos()
    rd=2*u*(7*B.pi()/30).cos()
    bound2=bound*blaschke(u)/(blaschke(rc)*blaschke(rd))
    print('Upper if the B pole is absent',bound2.upper().str(10))
    check(bound2<B('.07773'))
    check(B('1.9778')<rc and rc<B('1.993') and B('2.396')<rd and rd<B('2.409'))
    check(z0>0 and z0<B('.015') and den>rd**2)
    without_C=bound/blaschke(rd)
    print('Upper without C',without_C.upper().str(11))
    check(ell>B('9.034') and without_C<B('.14019'))
if __name__=='__main__':exclude()

