from rt2 import *
from scipy.ndimage import minimum_filter
from scipy.optimize import minimize
def separate(v,t,x):
    E=np.r_[np.arange(5.2,15,.008),np.arange(15,30,.02),np.arange(30,50,.1),np.arange(50,111,.5),170]
    ang=np.linspace(0,np.pi,241)
    n=len(np.unique(x))
    w=v.reshape(n,-1);u=t[:w.shape[1]]-1.25
    iy=np.arange(n)
    a=w@np.exp((9-E)*u[:,None])
    y=np.cos(ang[:,None]*iy)@a
    def f(z):
        co=np.cos(z[1]*iy);p=np.exp((9-z[0])*u)
        a=w@p
        return co@a,np.array([-co@(w@(u*p)),-(iy*np.sin(z[1]*iy))@a])
    i,j=np.nonzero((y==minimum_filter(y,3))&(y<3e-5))
    pts=[]
    for k,l in zip(i,j):
        if E[l]>70: continue
        opt=minimize(f,[E[l],ang[k]],jac=True,method='L-BFGS-B',bounds=[(5.2,190.),(0.,np.pi)],options={'ftol':1e-15,'gtol':1e-12})
        pts.append(opt.x)
    print('min',np.min(y),'cuts',len(pts),flush=True)
    if len(pts):
        E0,z=np.array(pts).T
        return np.exp((9-E0[:,None])*(t-1.25))*np.cos(z[:,None]*np.repeat(iy,len(u)))
    return np.zeros((0,len(t)))
src=src.replace('for r in [-1.,-.5,.5,1.]','for r in np.linspace(-1.,1.,21)').replace('max(0.,1.-2.6*(e-M))','1. if e<M+.04 else 0.').replace('R=np.vstack(rows)','''for W0 in cuts:constr(-full(W0),-4e-5)
    R=np.vstack(rows)''').replace('return ww','cuts.append(separate(ww,t,x));return ww').replace('obj[-2]=12600*top','obj[-2]=13200*top').replace('15.','15.').replace('np.arange(10.655,M+.52,.075)','np.arange(10.665,M+.5,.04)').replace('e<M+.04','e<M+.005').replace('232,50,tmin','232,48,tmin')
exec(src)
cuts=[]
if __name__=='__main__':
 b1,b2=sig((15.76,15.405))
 from try8lp import G1,G2
 for ii in range(8):
    ww=do(11.849,T=np.arange(1.25,3.51,.15),nx=6,dx=.28,eps=.62,cut=15.9,tail=15.3,top=1,pos=5.2,save='cert86p'+str(ii))
    if ww is None:break
    np.savez('tmp/exploration/opt86',w=ww,v1=b1,v2=b2)
    if not len(cuts[-1]):break

