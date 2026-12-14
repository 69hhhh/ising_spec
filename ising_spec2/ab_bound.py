"""Rigorous Arb checks for a mixed-vertex exclusion. Uses integer tests and two input moment forms."""
from certificate import ww,G,getH,hmax,check,json,Path
from flint import arb as B, arb_mat as M, ctx
from math import comb
ctx.prec=768
n=len(ww)
T=B('0.0000021')
r=B('.72478146')
p=B('.929895')
u=(1+B(5).sqrt())/2
den=(1+u)**2
lam=((u-1)/(u+1))**2
z0=(1-(1-lam).sqrt())/(1+(1-lam).sqrt())

def identity(n):
    return M([[int(i==j) for i in range(n)] for j in range(n)])
def covariances(N=6):
    g=M(G)
    ix=[(j,ww.index(w[1:])) for j,w in enumerate(ww) if w and w[0]==7]
    E=M([[int(k==0) for k in range(n)]]+[[int(k==i)-r*int(k==j) for k in range(n)] for i,j in ix])
    F=M([[0]*n]+[[r*int(k==j) for k in range(n)] for i,j in ix])
    V=g*E.transpose()*(E*g*E.transpose()).inv()
    c=M([[V[i,0]] for i in range(n)])
    D=V*F*T
    R=g-V*E*g
    nominal=c*c.transpose()
    # weighted Cauchy inequality on 2N summands
    weights=[B('.78'),B('.12')]+[B('.1')/(2*N-2)]*(2*N-2)
    err=M(n,n)
    L=identity(n)
    for k in range(N):
        err+=L*R*L.transpose()*((1/p-1)/weights[2*k])
        L=L*D
        base=nominal if k+1<N else g/p
        err+=L*base*L.transpose()/weights[2*k+1]
    return nominal,err
def powers():
    # row of coefficients of the word polynomial in the A light-cone fraction
    out=[]
    for w in ww:
        v=[B(1)]
        for j in w:
            ratio=2*(B.pi()*j/5).cos()/u**j
            b=[ratio*comb(j,i)*(-1)**i for i in range(j+1)]
            b[j]+=1
            v=mul(v,b)
        out.append(v+[0]*(39-len(v)))
    return M(out)
def mul(a,b):
    z=[B(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
def avg():
    # mean of x_+^k and x_-^k as polynomial in v=cos(t/2)^2
    a,b=[B(1),(1-u**2)/den],[B(0),1/den]
    rows=[[B(1)],[y/2 for y in a]]
    for k in range(2,77):
        f=mul(rows[-1],a)
        for i,val in enumerate(mul(rows[-2],b)):f[i]-=val
        rows.append(f)
    return M([v+[0]*(77-len(v)) for v in rows])
def polynomials():
    w,H=getH(40)
    check(w==ww)
    V=M(json.loads(Path('data/ab.json').read_text()))/B(10)**55
    check(V.ncols()==n and V.nrows()==9)
    Q=V.transpose()*V
    mass=M(hmax*H-28*G)
    norm=sum(Q[i,j]*mass[i,j] for i in range(n) for j in range(n))
    check(B('.999')<norm and norm<1)
    print('Total budget',norm.str(10))
    P=powers()
    rows=[]
    for X in covariances():
        R=M([[Q[i,j]*X[i,j]/norm for j in range(n)] for i in range(n)])
        K=P.transpose()*R*P
        rows.append([sum(K[i,j-i] for i in range(39) if 0<=j-i<39) for j in range(77)])
    Z=M(rows)*avg()
    return [list(reversed(row)) for row in Z.tolist()]
def at(row,x):
    z=row[0]
    for c in row[1:]:z=z*x+c
    return z
def lower(rows,N=4096):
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
    points=[z0]+[(1-w)/(1+w) for w in [(1-m**2/den).sqrt() for m in (2*(B.pi()/30).cos(),2*u*(7*B.pi()/30).cos())]]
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
        loghy=(h*y).log()
        for j,z in enumerate(points):
            values[j]+=(1-z**2)/(1+z**2-2*z*cosine)*loghy/N
    print('Cells',N,'maximum relative error at most',emax.str(9))
    # exact Poisson average of log cos(t/2)
    check(emax<B('.03801'))
    logs=[value+((1+z)/2).log()+2*B('.96').log() for value,z in zip(values,points)]
    value=logs[0]
    def dist(z,m):
        w=(1-m*m/den).sqrt()
        x=(1-w)/(1+w)
        return (z-x)/(1-z*x)
    coeff=[]
    for z,log in zip(points[1:],logs[1:]):
        derivative=4*den*(1-z)/(1+z)**3
        coeff.append((log/2).exp()*dist(z,1)*dist(z,u)/(derivative*z*(z-z0)))
    check(coeff[0]>0 and coeff[1]>0 and coeff[0]<B('3.009') and coeff[1]<B('13.579'))
    check((B('.082')/B('.06155')-1)>B('.02')*(B('3.009')+B('13.579')))
    print('Residue coefficients',*[d.upper().str(9) for d in coeff])
    print('Poisson upper',value.upper().str(9))
    print('Residue lower',((B('.082')/B('.06155')-1)/sum(coeff)).lower().str(9))
    return value
def exclude():
    check(T*r>B('.00000148'))
    rows=polynomials()
    ell=lower(rows)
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
    without_D=bound/blaschke(rc)
    print('Hardy extrema if C, respectively D, is missing',without_C.str(8),without_D.str(8))
    check(B('.14')<without_C and without_C<B('.146'))
    check(B('.30')<without_D and without_D<B('.311'))
    print('Pole, residue and one-pole comparisons passed.')
if __name__=='__main__':exclude()




