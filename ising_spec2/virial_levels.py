"""Higher energy lower enclosures for the oblique cylinder count.
The chiral series and Gram loops below follow ising_spec1/plane.py.
See the accompanying manuscript for the extended error margins.
"""
from verify_plane import getHV, diag, labels, need, make, lru_cache, block_diag, np
from math import floor, ceil
from pathlib import Path
@lru_cache(None)
def coeffs(a,o,s,L):
    q=1<<72
    x=[q]
    for i in range(1,L+1):
        if not a:y=(8*i-8+s*(1-4*o))*x[-1]//(8*i)
        elif i==1:y=s*q//2
        else:y=(2*s*x[-1]+(4*i-8-s)*x[-2])//(4*i)
        x.append(y)
    f=np.array(x,dtype=float)*2.**-72
    if s==1:need(np.sum(f*f)<1.4 and max(abs(f[255:257]))<.0023)
    else:need(sum(abs(f))<7)
    return f
@lru_cache(None)
def polys(a,Q):
    ns,r,V=make(Q)
    A,B=(r,ns) if a else (ns,r)
    X=V.T if a else V
    d=(1+a)*Q
    n=len(X)
    F=[]
    for m in range(d//2+1):
        T=X[:,B[m*(2-a)]]
        F.append(T@T.T)
    F=np.array(F)
    t=np.zeros(n,int)
    for j,I in enumerate(A):
        if I:t[I]=j
    D=(t[:,None]+t[None,:])*(a+1)//2
    P=np.zeros((d+1,n,n))
    z=np.arange(d//2+1)
    for odd in range(2-a):
        v=coeffs(a,odd,-1,len(z))
        W=np.where(z[None,:]<=z[:,None],v[z[:,None]-z[None,:]],0)
        mask=np.ones((n,n),bool) if a else (t[:,None]+t[None,:])%2==odd
        P[:len(z),mask]=W@F[:,mask]
    for m in range(d+1):
        mask=np.nonzero((D>=m)&(D<2*m))
        P[m][mask]=P[D[mask]-m,*mask]
        P[m][D<m]=0
    need(np.max(abs(P).sum(0)) < 3 and np.max(abs(F))<1.01 and n<=620)
    return P,t
def gram(N,p,a,Q,c,M=65536):
    l,r,_=labels(N,p,a,Q)
    l=l.astype(int);r=r.astype(int)
    P,t=polys(a,Q)
    n=len(l)
    out=np.zeros((n,n))
    tail=np.zeros_like(out)
    for odd in range(2-a):
        d=len(P)
        skip=2-a
        j=np.arange((N-p)//skip+1,M)
        D=p+skip*j+(1-a)*.125
        f=coeffs(a,odd,1,M+2*Q)
        idx=j[:,None]-np.arange(d)[None,:]
        idx2=idx+p*(1+a)
        F=(np.where(idx2<0,0,f[idx2]).T/(.93*D-c))@np.where(idx<0,0,f[idx])
        W=(F@P.reshape(d,-1)).reshape(P.shape)
        x,y=np.triu_indices(n)
        if not a:
            k=t[r]
            m=(k[x]+k[y])%2==odd
            x,y=x[m],y[m]
        out[x,y]=out[y,x]=np.einsum('ij,ij->j',P[:,l[x],l[y]],W[:,r[x],r[y]])
        B=abs(P).sum(0)
        tail[x,y]=tail[y,x]=B[l[x],l[y]]*B[r[x],r[y]]
        need(np.max(abs(F)) < .50 and tail.sum(0).max()<400 and .93*D[0]-c>3)
    return out
def schur(N,p,Q,c,g=9):
    return g*g*block_diag(*[gram(N,p,a,Q,c) for a in [0,1]])


root=Path(__file__).resolve().parent
def run():
    low=np.loadtxt(root.parent/'ising_spec1/tmp/gap_bands.txt',dtype=int)[:17]
    pp=[0,1,2,3,4,5,6,0,1,7,2,3,4,8,5,9,6]
    rank=[pp[:i].count(p)+int(p==0) for i,p in enumerate(pp)]
    match={(p,k):i for i,(p,k) in enumerate(zip(pp,rank))}
    data=[]
    for p in range(21):
        N=24 if p==0 else 23 if p<=10 else 22
        Q=24 if p==0 else 34 if p<=12 else 42
        H,V=getHV(N,p,Q,9)
        e=diag(H)[0]
        lo=.93*np.sort(np.diag(H))-2.51
        hi=e+11.001123
        for c in (([9.3,11.5,13.2] if 0<p<=9 else [])+[18.3]):
            S=schur(N,p,Q,c)
            assert .93*(N+1)-c>3.01
            lo=np.maximum(lo,np.minimum(diag(H-S)[0]+10.99449,c-2.50501))
            if c<14:
                th=floor(1000*(.93*(N+1)-c)/(1.07*(N+1)+24.51))/1000
                need(th>0 and th*(1.07*(N+1)+24.502)+1.e-6<.93*(N+1)-c)
                # only apply below the complementary spectral cutoff
                upper=diag(H-th*S)[0]+11.00164
                hi=np.where(hi<c-2.51,np.minimum(hi,upper),hi)
        for k in range(int(p==0),len(e)):
            l=floor(lo[k]*10000)-1
            u=ceil(hi[k]*10000)+1
            if (p,k) in match:
                i=match[p,k]
                l=max(l,low[i,0]);u=min(u,low[i,1])
            need(l<u)
            data.append((p,k,l,u))
        print('p dim',p,len(H),'first bound',round(lo[int(p==0)],5),flush=True)
    data.sort(key=lambda z:z[2])
    need([match[d[:2]] for d in data[:17]]==list(range(17)))
    np.savetxt(root/'data/virial_levels.txt',data,fmt='%d')
    print('total retained with multiplicities',sum(1+int(p>0) for p,k,l,u in data))
if __name__=='__main__': run()

