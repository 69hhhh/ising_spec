import bgang as a
import inspect
import numpy as np
exec(inspect.getsource(a.matrix).replace('M*d**2','M*0*d**2').replace('M*d**3','M*0*d**3').replace('u*.0006','u*.00012').replace('h[:K]','np.minimum(h[:K],.018)').replace('5*t','10*t'),a.__dict__)
def losses(inv,tag):
    K=inv.shape[0]//3
    z=np.load(f'tmp/exploration/bgh2{tag}.npz')
    t=z['t'];x=z['x'];wt=z['w']
    E=a.c[:K]
    A=np.cos(np.outer(x,a.p[:K]))*np.exp(np.outer(t,9-E))*a.mult[:K]
    B=A/(1+A.sum(1)*np.exp(-t*9))[:,None]
    V=-((wt*t)@B)*a.h[:K]
    y=V@inv[:K,:K]
    print('raw',round(np.linalg.norm(V,1),4),'qr',round(np.linalg.norm(y,1),5),round(np.linalg.norm(y),5),np.round(np.linalg.norm(inv[:35],axis=1),3),flush=True)
if __name__=='__main__':
    K=530
    for n in (4,6):
        inv=a.estimate(xmax=2.75,tmin=1.35,tmax=4.45,nuis=n,dt=.07,tol=1e-16,dx=.077,K=K)
        for j in [0,2,6]:losses(inv,j)
        np.save(f'tmp/exploration/ang{n}',inv[:K,:K])

