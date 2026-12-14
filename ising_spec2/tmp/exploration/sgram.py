from sprobe import *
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
    need(np.max(abs(P).sum(0)) < 2 and np.max(abs(F))<1.01 and n<=600)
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
        need(np.max(abs(F)) < .50 and tail.sum(0).max()<2000 and .93*D[0]-c>3)
    print("tail",a,kind,max(tail.sum(0).max(),tail.sum(1).max()),np.max(abs(F)),flush=True)
    return out



def test(N,p=8,c=14.4):
 Q=N+p
 H,V=getHV(N,p,Q,9)
 Z=space(N,p,Q)
 Y=space(N,-p,Q)
 X=matrix(Y,Z,Q)
 T=np.zeros_like(V)
 T[:len(X),len(X):]=X
 T[len(X):,:len(X)]=X.T
 e,O=eigh(H,driver='evd')
 l=space(N,0,Q)
 # Orient by the overlap with an unperturbed R-sector ground-state descendant for diagnostics.
 # Relative phase must be checked separately against the vacuum.
 print('n',len(e),'e',e[:5],flush=True)
 M=O.T@T@O
 print('matrix',M[:3,:3])
 O[:,1]*=-np.sign(M[0,1])
 M=O.T@T@O
 S,R,J=[81*O.T@block_diag(*[gram(N,p,a,Q,c,k) for a in [0,1]])@O for k in range(3)]
 print('S',S[:3,:3],'R',R[:3,:3],'J',J[:3,:3])
 for i,j in [(0,1),(1,0)]:
    D=e-e[i];D[i]=1;G=1/D;G[i]=0
    L=G*M[:,j]
    print('i',i,'w',np.sqrt(S[i,i]),'l0',np.linalg.norm(L),'l',np.sqrt(L@S@L+J[j,j]/81+2*L@R[:,j]/9),'cross',S[i]@L+R[i,j]/9,'K',eigsh(np.sqrt(abs(G))[:,None]*S*np.sqrt(abs(G)),1,return_eigenvectors=False)[0],'N',np.sqrt(eigsh(G[:,None]*S*G,1,return_eigenvectors=False)[0]),flush=True)
 b=eigsh(S,1,return_eigenvectors=False)
 print('norm',b,'diag',abs(M[0,1]))
if __name__=='__main__':test(int(sys.argv[1]))

