from tcs import *
def base(a,odd,M,s):
    f=np.zeros(M+1)
    f[0]=1
    for i in range(1,M+1):
        if a: f[i]=(.5*s*f[i-1]+(i-2-.25*s)*f[i-2])/i
        else: f[i]=(s*(.125-.5*odd)+i-1)/i*f[i-1]
    return f
@lru_cache(None)
def poly(a,Q):
    S=sorted(set(i for q in range(0,Q+1,1+a) for i in basis(1-a,q)),key=lambda t: (sum(t),t))
    n=len(S)
    d=(1+a)*Q
    F=[]
    for m in range(d+1):
        J=basis(a,m*(2-a))
        A=cmat(J,S).T if a else cmat(S,J)
        F.append(A@A.T)
    F=np.array(F)
    u=np.array([sum(t) for t in S]);D=(u[:,None]+u[None,:])*(a+1)//2
    P=np.zeros_like(F)
    z=np.arange(d+1)
    for odd in range(2-a):
        v=base(a,odd,d,-1)
        W=np.where(z[None,:]<=z[:,None],v[z[:,None]-z[None,:]],0)
        mask=np.ones((n,n),bool) if a else (u[:,None]+u[None,:])%2==odd
        P[:,mask]=W@F[:,mask]
    print('poly',a,Q,n,'over',abs(P*(z[:,None,None]>D)).max(),'L1',abs(P).sum(0).max())
    P[z[:,None,None]>D]=0
    return S,P

def big(N,p,a,alpha,C,E,M=8192):
    # S = g^2 Vlo,hi (alpha Dhi-C-E)^-1 Vhi,lo
    S,P=poly(a,N+p)
    t=states(N,p,a)
    l,r=np.array([(S.index(i),S.index(j)) for d,(i,j) in t]).T
    n=len(l)
    out=np.zeros((n,n))
    for odd in range(2-a):
        d=len(P)
        skip=2-a
        j=np.arange((N-p)//skip+1,M)
        D=p+skip*j+(1-a)*.125
        f=base(a,odd,M+p+1,1)
        idx=j[:,None]-np.arange(d)[None,:]
        idx2=idx+p*(1+a)
        F=(np.where(idx2<0,0,f[idx2]).T/(alpha*D-C-E))@np.where(idx<0,0,f[idx])
        Q=(F@P.reshape(d,-1)).reshape(P.shape)
        x,y=np.triu_indices(n)
        if not a:
            k=np.array([len(S[i]) for i in r])
            m=(k[x]+k[y])%2==odd
            x,y=x[m],y[m]
        out[x,y]=out[y,x]=np.einsum('ij,ij->j',P[:,l[x],l[y]],Q[:,r[x],r[y]])
    return out
def data(N,p,g,alpha,C,E):
    d,M=matrix(N,p)
    a,b=M.shape
    V=np.zeros((len(d),)*2)
    V[:a,a:]=M;V[a:,:a]=M.T
    H=np.diag(d)-g*V
    Z=np.zeros_like(V)
    Z[:a,:a]=big(N,p,0,alpha,C,E)
    Z[a:,a:]=big(N,p,1,alpha,C,E)
    return H,V,g*g*Z
if __name__=='__main__':
 for g in [7,8]:
    for N in [16,18,20]:
        H,V,S=data(N,0,g,.93,g*1.76,1)
        e,U=eigh(H);r=U.T@S@U
        print(g,N, np.diag(r)[:6].round(4),np.linalg.eigvalsh(S)[[0,-1]])
        print('gaps', (np.linalg.eigvalsh(H-S)[:7]-e[0]).round(4), (e[:7]-e[0]).round(4))
