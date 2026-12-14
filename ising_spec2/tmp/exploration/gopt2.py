from gopt import *
import itertools
trees=np.array([[(0,1),(1,2),(2,3)]])
def pre():
    Lt=[]
    for es in itertools.combinations(itertools.combinations(range(4),2),3):
        y=np.eye(4)[np.array(es)]
        v=y[:,0,:3]-y[:,1,:3]
        if abs(np.linalg.det(v))<.1:continue
        for sg in [(1,1,1),(1,1,-1),(1,-1,1),(1,-1,-1)]:
            sx=np.zeros((3,6))
            sx[:,[list(itertools.combinations(range(4),2)).index(i) for i in es]]=np.linalg.inv(v)*sg
            Lt.append(sx)
    return np.stack(Lt)
A=pre();I,J=np.triu_indices(4,1)
def wt(p):
    m,g,l,q=p;w=np.zeros(16)
    for j in range(3):
        w[1<<j]=w[15-(1<<j)]=g[j]
        w[7-(1<<j)]=w[8+(1<<j)]=m.sum()-m[j]
    w[7]=w[8]=l
    return w
def allv(Q,w):
    T=np.argsort(Q)
    v=np.take_along_axis(Q,T,axis=-1)
    return np.sum(np.diff(v,axis=-1)*w[(1<<T[...,0:1])+np.c_[[]]] if False else np.diff(v,axis=-1)*w[np.cumsum(1<<T[...,:3],axis=-1)],axis=-1)
def costs(r,par,j,ne=18,mode=0):
    m,g,l,q=par
    rad=np.insert(r[:2],j,1.)
    a=r[2:]
    V=np.r_[np.exp(1j*a)*rad,0.]
    phi=np.arange(ne)*(np.pi/ne);e=np.r_[phi,np.angle(V[I]-V[J])]
    u=np.real(V*np.exp(-1j*e[:,None]))
    ds=np.abs(V[I]-V[J]);Z=np.column_stack((A@ds,np.zeros(len(A))))
    keep=(np.max(abs(Z[:,I]-Z[:,J])-ds,axis=1)<1.e-10)
    Z=Z[keep,:]
    if mode==1:Z=np.abs(V-V[:,None])
    if mode==2:Z=np.abs(V[None,:])
    F=Z[:,None,:]+u[None,:,:];G=Z[:,None,:]-u[None,:,:]
    w=wt(par);w0=.5*(allv(F,w)+allv(G,w))
    return w0.max()-((q[:,0]-1j*q[:,1])@V[:3]).real
def opt2(h,x,t,mode,l=4.9999):
    p=setup(h,x,t,mode,l)
    th=np.angle(p[-1][:,0]+1j*p[-1][:,1])
    sols=[]
    for j in [2]:
        for i in [0,1,2,3]:
            r=minimize(one,np.r_[i//2,i%2,th],args=(p,j),bounds=[(0,1)]*2+[(None,None)]*3,method='SLSQP',options={'ftol':1.e-9})
            z=minimize(costs,r.x,args=(p,j,12,1),bounds=[(0,1)]*2+[(None,None)]*3,method='SLSQP',options={'ftol':1.e-8,'maxiter':40})
            sols.append((costs(z.x,p,j),j,z.x,r.fun,z.fun))
    v,j,z,y,f=min(sols,key=lambda s:s[0]);print(h,x,t,mode,np.round([y,f,v],5),np.round(np.r_[np.insert(z[:2],j,1),z[2:]/ga],2),flush=True)
if __name__=='__main__':
 for h in [0,3,6,9]:
    for mode in [0,1,2]:
        for x in [.01,.27,.49]:opt2(h,x,min(.065,x*.2),mode)

