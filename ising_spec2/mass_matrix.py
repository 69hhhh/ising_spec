"""Compute the two forms of second_shell.tex on charge words by integer arithmetic."""
import sys,json,time
from math import comb,prod,factorial as fac
from pathlib import Path
from functools import cache
import fusion_gram as f
from flint import fmpz_mat as Mat,fmpq as Q,fmpq_mat as QM,arb,arb_mat,ctx
def check(ok):
    if not ok:raise ArithmeticError('exact comparison failed')
@cache
def y(n):return f.cl.states('R',n)
@cache
def coeff(s):
    num=(-1)**(len(s)//2);den=2**(len(s)//2)
    for i in s:
        num*=comb(2*(i//2),i//2)
        den*=4**(i//2)
        for j in s:
            if j>i:num*=j-i;den*=j+i
    return num,den
@cache
def inputs(n):
    return tuple(s for j in range(n,-1,-1) for s in f.x(j))
def row(n,t):
    # row t in Ramond coordinates of 2^(4n+8) sigma(1)
    a,b=coeff(t)
    nums={i:prod(i+j for j in t) for i in range(1,2*n+1,2)}
    dens={i:prod(i-j for j in t) for i in range(1,2*n+1,2)}
    a<<=4*n+8
    def val(s):
        r,k=coeff(s)
        for i in s:r*=nums[i];k*=dens[i]
        z,rem=divmod(a*r,b*k)
        if rem:raise ArithmeticError((s,t))
        return z
    return [val(s) for s in inputs(n)]
def Rstep(r,M):
    # 4L_-1 in R
    out=[[0]*M.ncols() for _ in y(r+1)]
    ix={s:i for i,s in enumerate(y(r+1))}
    for s,v in zip(y(r),M.tolist()):
        for t,a in f.cl.move('R',1,s):f.add(out[ix[t]],a,v)
    return Mat(out)
def columns(n):
    raw=json.loads(Path("data/words40.json").read_text())
    W=[];d=[];wds=[]
    for w,v,b in raw:
        j=2+sum(w)
        if j>n:continue
        W.append(f.climb(j,n,v));d.append(b*4**(n-j));wds.append(w)
    return wds,W,d
def forms(n,W,verbose=True):
    check(n%2==0)
    start=time.monotonic()
    q=len(W);r=n-1;X=[];g=Mat(q,q)
    den0=4**n*fac(n)
    for j in range(n+1):
        a=(-4)**(n-j)*(fac(n)//fac(j))
        if len(f.x(n-j)):
            U=Mat(W).transpose()*a
            g+=U.transpose()*U
            X+=U.tolist()
        if j<n:W=[f.L(n-j,-1,u) for u in W]
    check(len(X)==len(inputs(n)))
    X=Mat(X);h0=4**r*fac(r);C=None
    for j in range(n):
        if j>0:C=Rstep(j-1,C)
        data=[];last=[]
        for t in y(j):
            v=row(n,t)
            if j==r:last.append(v[:len(f.x(n))])
            data.append(v)
        M=Mat(data)*X
        M*=((-1)**j)*4**j*(fac(r)//fac(r-j))
        C=M if j==0 else C+M
        if verbose and j%3==0:print("R",j,len(data),round(time.monotonic()-start,2),flush=True)
    B=Mat([[z*(1 if len(t)%2 else 2) for z in v] for t,v in zip(y(r),last)])*Mat(X.tolist()[:len(f.x(n))])
    h=B.transpose()*C*(-2*(2*n-1))
    check(h==h.transpose())
    return g,h,h0*2**(8*n+16)
def save(n):
    words,W,d=columns(n)
    g,h,b= forms(n,W)
    def normal(Z,m):
        return QM([[Q(Z[i,j]*d[0]**2,g[0,0]*m*d[i]*d[j]) for j in range(len(d))] for i in range(len(d))])
    G=normal(g,1);H=normal(h,b)
    raw=json.loads(Path('../ising_spec1/tmp/fusion_gram.json').read_text())
    ids=[raw['words'].index(w) for w in words]
    check(all(G[i,j]==Q(raw['g'][u][v]) for i,u in enumerate(ids) for j,v in enumerate(ids)))
    check(H[0,0]==Q(45,8))
    print('Gram and mass form normalizations checked',len(d),flush=True)
    Path(f'data/mass{n}.json').write_text(json.dumps(dict(words=words,H=[[str(x) for x in row] for row in H.tolist()])))
    ctx.prec=640
    S=arb_mat(G).inv()*arb_mat(H)
    vals=S.eig()
    for x in sorted(vals,key=lambda x:float(x.real))[:9]:
        print(x.str(14),(x.real*arb('11.042786667')*8/15).sqrt().str(12))
if __name__=='__main__':save(int(sys.argv[1]))

