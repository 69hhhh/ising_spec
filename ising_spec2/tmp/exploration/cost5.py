from tight import *
import adhard as ad
from scipy.special import beta,roots_legendre
import probe
import copy
def replace(c0,j,x0=probe.c):
    cc=copy.copy(c0)
    ad.R4=singlevec(j)
    sa=c0.S
    X0=(1+(1-r[j]**2)/sa +np.outer([1,-1],np.sqrt((1-c0.t/sa)*(1-(1-r[j])**2/sa))))/2
    cc.Z=ad.Zmake(x0,X0)
    return cc
def sub(c0,j,ix,x0=probe.c):
    cc=replace(c0,j,x0)
    cc.p=cc.poles[ix];cc.b=(cc.yc*cc.c)[ix]
    cc.pi=(1-cc.p[:,None]**2)/(1+cc.p[:,None]**2-2*cc.p[:,None]*np.cos(v))*(w/k)
    cc.H=np.linalg.inv(1/(1-np.outer(cc.p,cc.p)))
    return cc
def outer(cc,Q):
    Z=cc.Z;QZ=(Q@Z.reshape(n,-1)).reshape(Z.shape)
    Y=np.maximum((Z*QZ).sum(0).mean(0),1e-20)
    def O(z):
        pi=(1-z[:,None]**2)/(1+z[:,None]**2-2*z[:,None]*np.cos(v))*(w/k)
        return np.sqrt((1+z)/2)*np.exp(.5*pi@np.log(Y*cc.h))
    return O
def lin(cc,O,j,tests):
    b=r[j];t=cc.t
    x0,w0=roots_legendre(280);x=(x0+1)/2;w0=w0/2
    y=np.sqrt(x);w1=(1+y)*(1+b*y)
    q=-(1-y)*(1-b*y)/w1
    ker=135*np.sqrt(b)/(8*m)/O(q)/np.prod(dist(q[None,:],cc.poles[:,None]),0)
    if cc.zero:ker*=(1-x)**2/w1**2
    else:ker*=-1
    fun=lambda a,h:w0*x**a*(1-x)**h/beta(a+1,h+1)*ker
    est=np.array([fun(*f) for f in tests])@q[:,None]**np.arange(100)
    vec=cc.b*O(cc.p)/np.sqrt((1+cc.p)/2)
    L=cc.p[:,None]**np.arange(100)/vec[:,None]
    return np.vstack([L,est])
def show(A,z0,ix):
    B=A[ix];z0=z0[ix]
    K=np.linalg.inv(B@B.T)
    o=z0@K@z0
    print('base',ix,o,'deriv',np.round(z0@K,3),'scale',np.round(np.diag(K)**.5,3),flush=True)
    C=A@B.T@K
    print('means',np.round(C@z0,7),'std',np.round(np.linalg.norm(A-C@B,axis=1)*np.sqrt(max(0,1-o)),6))
    return C
if __name__=='__main__':
 for j,c0 in [(4,adg)]:
    cc=sub(c0,j,([0,1,2] if j==2 else [0,1,4]))
    if j==4:cc.b[-1]=0
    o,Q=opt2([cc],0,220)
    print('actual',o,end=' ')
    ell(cc,Q)
    O=outer(cc,Q)
    if j==4: continue
    A=lin(cc,O,j,[(24,18),(5,35),(40,20),(40,30)])
    for ix in [[0,1],[0,1,2],[0,1,3],[0,1,3,4]]:
        C=show(A,np.array([1,1,1,.65665,.24838]),ix)
        print('lin',C[2],C[3],C[4])
    B=A[[0,1,3]]
    for t in [.01,.02,.04,.05,.07,.1]:
        pa=np.exp(-np.sin(12*j0)*t/2);pb=pa*np.exp(-np.sin(6*j0)*t/2)
        show(A,np.array([pa,pb,1,.62086,.24838]),[0,1,3])


