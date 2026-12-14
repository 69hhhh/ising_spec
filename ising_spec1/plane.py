from virasoro import *
from math import pi,exp,sqrt
from scipy.linalg import eigh,block_diag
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
    else:need(sum(abs(f))<5)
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
    need(np.max(abs(P).sum(0)) < 2 and np.max(abs(F))<1.01 and n<=300)
    return P,t
def labels(N,p,a,Q):
    A=make(Q)[a]
    return np.array([(i,j,k+p+a*.125) for k in range(0,N+1-p,1+a) for i in A[k+2*p] for j in A[k]],int if a==0 else float).reshape(-1,3).T
def getHV(N,p,Q,g):
    l,r,d=labels(N,p,0,Q);L,R,D=labels(N,p,1,Q)
    X=make(Q)[2]
    M=X[np.ix_(l,L.astype(int))]*X[np.ix_(r,R.astype(int))]
    dim=len(l)+len(L)
    V=np.zeros((dim,dim))
    V[:len(l),len(l):]=M
    V[len(l):,:len(l)]=M.T
    return np.diag(np.r_[d,D])-g*V,V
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
        need(np.max(abs(F)) < .50 and tail.sum(0).max()<200 and .93*D[0]-c>3)
    return out
def schur(N,p,Q,c,g=9):
    return g*g*block_diag(*[gram(N,p,a,Q,c) for a in [0,1]])

