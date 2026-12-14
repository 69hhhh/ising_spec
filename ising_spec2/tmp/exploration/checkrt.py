from rt5 import *
def check(file):
 z=np.load(file);t,x,w=z['t'],z['x'],z['w']
 T=np.unique(t);X=np.unique(x)
 y=w.reshape(len(X),-1);ang=np.arange(len(X))
 def f(E,p):
    return np.sum(np.exp((9-E[:,None])*T)*(np.cos(p[:,None]*X)@y),axis=1)
 def integral2(m):
    E0=np.linspace(0,1,4001)
    v=[]
    for a in m:
        u=np.sqrt(15.9**2-a**2)*E0
        v.append(2*np.trapezoid(f(np.hypot(a,u),u),u))
    return np.array(v)
 print('integrals',integral2([5.33,8.62,10.60,10.66,11,11.84,12.3,12.6,12.9,13.1,13.4,14.,15.]))
 gs=(1+np.sqrt(5))/2;C=2*np.cos(np.pi/30);D=2*gs*np.cos(7*np.pi/30)
 A=np.linspace(5.32729,5.33617,15)
 g=integral2((A[:,None]*np.array([1,gs,C,D,2])).ravel()).reshape(-1,5)
 print('sum',g@np.array([1,1,1,1,-.25]))
 E=np.linspace(5.22,27,8000);p=np.linspace(0,np.pi,201)
 k=(np.cos(p[:,None]*ang)@y)@np.exp((9-E[None,:])*(T[:,None]-t.min()))
 lo=k.min(0);hi=k.max(0)
 for l,r in [(5.22,10.45),(10.45,13.85),(13.85,15.46),(15.46,27)]:
    a=(l<=E)&(E<r);print(l,r,lo[a].min(),hi[a].max(),E[a][lo[a].argmin()])
 print(np.sum(abs(y),axis=1))
 if __name__=='__main__':print(z['sol'][-9:])
if __name__=='__main__':check("tmp/exploration/rt5_(0.1, 0.96, 2.0).npz")

