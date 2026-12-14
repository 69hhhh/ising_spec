import numpy as np
import math,sys
from functools import cache
from scipy.sparse import csr_matrix,eye
import scipy.linalg as sla
from math import factorial as fac, comb
from scipy.special import beta
import fusion_gram as f
@cache
def l(n,k):
    if k<0:return l(n+k,-k).T.tocsr()
    if k==0:return eye(len(f.x(n)),format='csr')*n
    p=f.moves(n,k)
    if not p:return csr_matrix((len(f.x(n+k)),len(f.x(n))))
    j,i,v=zip(*p)
    return csr_matrix((np.array(v)*.25,(i,j)),shape=(len(f.x(n+k)),len(f.x(n))))
@cache
def prim(n):
    if n==2:return np.array([[-1.]])
    k=len(f.x(n))-len(f.x(n-1))
    if k==0:return np.zeros((len(f.x(n)),0))
    D=l(n-1,1)
    # build projection of kernel by sparse LU
    from scipy.sparse.linalg import splu
    R=np.random.default_rng(n).normal(size=(D.shape[0],k))
    Y=splu((D.T@D).tocsc()).solve(D.T@R)
    P=np.linalg.qr(R-D@Y,mode='reduced')[0]
    P-=D@splu((D.T@D).tocsc()).solve(D.T@P)
    P=np.linalg.qr(P,mode='reduced')[0]
    assert np.linalg.norm(D.T@P)<1.e-9
    return P
def pos(n):
    return slice(len(f.x(n-1)),len(f.x(n)))
def double(m,n):
    X=csr_matrix((len(f.x(m)),len(f.x(n))))
    for k in range(2,m+1): X+=l(m-k,k)@l(n,m-k-n)
    for k in range(-1,n+1):X+=l(n-k,m-n+k)@l(n,-k)
    return X
def res(n):
    # (-2049 :T D^4T: + 1720 :T D^2:TT::)
    m=n+7
    Z=csr_matrix((len(f.x(m)),len(f.x(n))))
    def two(m,n):
        a=m-n
        h=csr_matrix((len(f.x(m)),len(f.x(n))))
        if a in [4,5]:return h
        h=(a-4)*(a-5)*(1720*double(m,n)-2049*(a-2)*(a-3)*l(n,a))
        return h
    for k in range(2,m+1):Z+=l(m-k,k)@two(m-k,n)
    for k in range(-1,n+1):Z+=two(m,n-k)@l(n,-k)
    return Z*(-1/128)
def charges(n):
    import time
    M=np.zeros((len(f.x(n+7)),len(f.x(n+7))))
    st=time.time()
    for j in range(2,n+1):
        if prim(j).shape[1]==0:continue
        V=res(j)@prim(j)
        for i in range(j+7,j-1,-1):
            X=(prim(i).T@V)*math.sqrt(fac(2*i-1)*fac(2*j-1))/fac(i+j+6)/fac(j+7-i)
            M[pos(i),pos(j)]=X
            M[pos(j),pos(i)]=X.T
            if i>j:V=l(i,-1)@V
        if j%4==0:print(j,round(time.time()-st,2),flush=True)
    print(M[0,0],np.linalg.norm(M[:,0])**2,np.max(abs(M)),flush=True)
    np.save('tmp/exploration/qop%d'%n,M)
    return M
def lookup(n):
    import glob
    Q=np.load(sorted(glob.glob('tmp/exploration/qop??.npy'))[-1])
    k=len(f.x(n))
    return Q[:len(f.x(n+7)),:k]
def goals(n,Q=None):
    if Q is None:Q=lookup(n)
    X=[]
    for z in [.7247800564,-.7247800564*2*np.cos(2*np.pi/5)/((1+np.sqrt(5))/2)**7]:
        a,d,v=sla.svd(Q-z*np.eye(*Q.shape),full_matrices=False)
        X.append(v[-1]*np.sign(v[-1,0]))
        print(n,z,d[-3:],X[-1][0],flush=True)
    return np.array(X)
def weight_ij(i,j,a,b):
    if i==j:return (beta(a+j+1,b+1)+j*beta(a+j,b+2))/beta(a+1,b+1)
    s=0
    for k in range(2,j-i+1):
        r=j-i-k
        s+=(-1)**r*comb(j-i-2,r)*beta(a+j-k,b+k+2)/fac(k+1)*math.sqrt(fac(2*j-1)*fac(2*i-1))/fac(2*i+r-1)
    return s/beta(a+1,b+1)
def M(n,a,b):
    z=np.zeros((len(f.x(n)),len(f.x(n))))
    for j in range(2,n+1):
        if not prim(j).size:continue
        z[pos(j),pos(j)]=np.eye(prim(j).shape[1])*weight_ij(j,j,a,b)
        for i in range(2,j-1):
            if not prim(i).size:continue
            z[pos(i),pos(j)]=weight_ij(i,j,a,b)*(prim(i).T@(l(j,i-j)@prim(j)))
    return z
if __name__=='__main__':
 n=int(sys.argv[1])
 charges(n)
 for k in range(16,n+1,4):goals(k)

