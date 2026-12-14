"""Momentum 8 to -8. Real finite checks, with error allowances in the accompanying note."""
from plane import *
from response_cylinder import less,norm
from scipy.linalg import block_diag,eigh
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
    need(np.max(abs(P).sum(0)) < 2 and np.max(abs(F))<1.01 and n<=450)
    return P,t
def gram(N,p,a,Q,c,kind=0,M=65536):
    l,r,_=labels(N,p,a,Q)
    l=l.astype(int);r=r.astype(int)
    P,t=polys(a,Q)
    l2,r2=((l,r) if kind==0 else (r,l))
    if kind==2:l,r=r,l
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
        if kind==1:x,y=np.indices((n,n)).reshape(2,-1)
        else:x,y=np.triu_indices(n)
        if not a:
            k=t[r]
            m=(k[x]+t[r2[y]])%2==odd
            x,y=x[m],y[m]
        for i in range(0,len(x),200000):
            j=x[i:i+200000];h=y[i:i+200000]
            out[j,h]=np.einsum('ij,ij->j',P[:,l[j],l2[h]],W[:,r[j],r2[h]])
        if kind!=1:out[y,x]=out[x,y]
        B=abs(P).sum(0)
        tail[x,y]=B[l[x],l2[y]]*B[r[x],r2[y]]
        if kind!=1:tail[y,x]=tail[x,y]
        need(np.max(abs(F)) < .12 and max(tail.sum(0).max(),tail.sum(1).max())<450 and .93*D[0]-c>3)
    print("tail",a,kind,max(tail.sum(0).max(),tail.sum(1).max()),np.max(abs(F)),flush=True)
    return out





def spectral(H):
    n=len(H)
    need(n==3689 and norm(H-H.T)<1.e-8)
    e,O=eigh(H,driver='evd',check_finite=True)
    need(np.max(abs(e))<55 and min(e[1:]-e[:-1])>=0)
    need(norm(O.T@O-np.eye(n))<2.e-10 and norm(H-(O*e)@O.T)<2.e-8)
    return e,O
def verify():
    N,p,Q,c=30,8,38,14.4
    H,V=getHV(N,p,Q,9)
    del V
    l,r,_=labels(N,p,0,Q)
    h,k,_=labels(N,p,1,Q)
    X=make(Q)[2]
    need(max(X.shape)<450)
    L=X[np.ix_(r,h.astype(int))]*X[np.ix_(l,k.astype(int))]
    T=np.zeros_like(H)
    T[:len(l),len(l):]=L
    T[len(l):,:len(l)]=L.T
    less(T,3.6);less(-T,3.6)
    e,O=spectral(H)
    print('Ritz first four',e[:4],flush=True)
    need(e[0]<-1.37 and e[1]<.79 and e[1]-e[0]>2.14 and e[2]-e[1]>1.51)
    M=O.T@T@O[:,:2]
    del T
    print('Transition',M[:2],flush=True)
    need(abs(M[0,1])<.00924)
    def build(kind):
        return 81*block_diag(*[gram(N,p,a,Q,c,kind) for a in (0,1)])
    S=build(0)
    less(S,1.79)
    low,_=spectral(H-S)
    print('Schur first four',low[:4], 'loss',e[:2]-low[:2],flush=True)
    need(np.max(e[:2]-low[:2])<.012 and low[2]>2.2)
    del H,_
    R=O.T@build(1)@O[:,:2]
    J0=build(2)
    less(J0,6)
    J=O[:,:2].T@J0@O[:,:2]
    S=O.T@S@O
    for i,j in ((0,1),(1,0)):
        D=e-e[i];D[i]=1;G=1/D;G[i]=0
        less((S*G).T*G,.0066)
        h=G*M[:,j]
        print('column',i,'h',np.linalg.norm(h),flush=True)
        need(np.linalg.norm(h)<.0135)
        for sign in (1,-1):
            y=sign*h
            y[i]-=1/9
            q=y@S@y+2*sign*y@R[:,j]/9+J[j,j]/81
            print('sign',sign,'squared linear norm',q,flush=True)
            need(0<q<.000435)
    print('All finite momentum comparisons passed.')
if __name__=='__main__':verify()


