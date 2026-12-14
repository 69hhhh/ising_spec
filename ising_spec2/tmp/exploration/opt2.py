import numpy as np
from scipy.sparse.linalg import LinearOperator,eigs
def load(k):return np.load('tmp/exploration/c_'+k+'.npy')
g=9*1.55**1.875
e=load('e');V=load('v');S=[load(str(i)) for i in [1,2]]
n=len(e)
I=np.zeros((n,2));I[1,0]=I[2,1]=1
def test(t1,t2,d1=.061,d2=.088,wt=0,xi=1.65,nh=0,exact=True):
    t=np.array([t1,t2]);ratio=np.sqrt(t/t[::-1])
    sub=np.array([.024,.026])
    d=np.array([d1,d2])
    delta=e[:,None]-e[None,1:3]+d
    G=1/(delta+I)*(1-I)
    p=G*(V[:,2:0:-1]-xi*I[:,::-1])+I[:,::-1]/g
    def mass(x):
        return np.column_stack([S[i]@x[:,i]/(t[i]-sub[i]) for i in [0,1]])
    def cross(x):
        Y=G*x
        K=G*(V@Y[:,::-1]-xi*Y[:,::-1])+(Y[:,::-1]+G*x[:,::-1])/g
        return t*Y-K/2+wt*G*Y
    def product(x):return mass(cross(x.reshape(n,2))).flatten()
    if exact:
        A=LinearOperator((2*n,2*n),matvec=product,dtype=float)
        eig=eigs(A,k=5,which='LR',return_eigenvectors=False,tol=1e-4)
        print('maxeig',np.real(eig),flush=True)
    v=np.stack([I*[1,0],I*[0,1],p-I*t],axis=-1)
    u=np.stack([mass(row) for row in v.transpose(2,0,1)],axis=-1)
    z=u.copy()
    for k in range(14):
        z=u+np.stack([mass(cross(row)) for row in z.transpose(2,0,1)],axis=-1)
    M=.25*v.reshape(-1,3).T@z.reshape(-1,3)
    x=np.linalg.solve(M[:2,:2],-d/2-M[:2,2])
    x[:]=0;y=np.r_[x,1.]
    loss=y@M@y+x@d
    print('t',t,'d',d,'xi',xi,'x',x,'loss',round(loss,7),'base',round((.1301-loss)/1.55**.125,7),flush=True)
    zz=-z[:,:,2]/2
    print("norms", np.linalg.norm(zz,axis=0),np.linalg.norm(G*zz,axis=0),np.linalg.norm(G**2*zz,axis=0))
    print("deriv", -np.sum(G**2*zz*(V[:,2:0:-1]-xi*I[:,::-1]+V@(G*zz)[:,::-1]-xi*(G*zz)[:,::-1]+zz[:,::-1]/g-t*zz),axis=0))
    return loss
if __name__=='__main__':
 for t1,t2 in [(.031,.020),(.036,.026),(.05,.034),(.072,.042)]:
    test(t1,t2,xi=1.45,exact=False)





