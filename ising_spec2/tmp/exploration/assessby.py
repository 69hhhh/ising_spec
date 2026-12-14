from byopt import *
def see(tag,C,save=0,dc=0):
 z=np.load("tmp/exploration/by"+tag+".npz");w=z['w'].reshape(8,-1).copy();w[0,0]+=dc
 E=np.r_[np.arange(5.225,20,.0005),np.arange(20,40,.002),np.arange(40,60,.03)]
 y=np.cos(np.arange(8)*np.linspace(0,np.pi,441)[:,None])
 a=w@np.exp((9-E[None,:])*(np.arange(16)*.16)[:,None])
 b=y@a
 hi=b.max(0);lo=b.min(0); del b
 print('check',tag,C,'pos',lo[E>=13.86].min(),E[E>=13.86][lo[E>=13.86].argmin()],flush=True)
 def mx(v,e0):
    i=np.where(E>=e0,v,-np.inf).argmax()
    return round(float(v[i]),10),round(float(E[i]),5)
 H1,H2=sig75(z['v1'],z['v2'],E)
 q=(1-np.exp(-.3*(E-10.458)))**2
 print('T1',mx(hi*np.exp(-1.03*(C-.54-9)),C-.54))
 for G,dt in [(1-H1,0.),(H1*(1-H2),.51)]:
    v=G*hi*np.exp(-1.03*1.5+dt*(E-10.5))
    print('gate',mx((v-.000001)/q,10.458),mx(-G*lo*np.exp(1.03*3.771),5.229))
 u=hi*H1*H2*np.exp(-1.03*1.5+.835*(E-10.5))
 for delta in [.18,.15,.12,.10,.08,.05,.03]:
    print('end',delta,mx(u,C-delta))
 if save:
    np.savetxt('data/by'+tag+'_f.txt',w,fmt='%.18g')
    for i in ['v1','v2']:np.savetxt('data/by'+tag+'_'+i+'.txt',z[i],fmt='%.18g')
def sig75(v1,v2,E):
 from scipy.special import eval_jacobi
 from scipy.integrate import cumulative_trapezoid
 t0=np.linspace(0,1,10000)
 def G(v):
    f=v@eval_jacobi(np.arange(len(v))[:,None],8,14,2*t0-1)
    Y=cumulative_trapezoid(t0**14*(1-t0)**8*f**2,t0,initial=0)
    return np.interp(np.exp(-.12*(E-5.229)),t0,Y/Y[-1])
 return G(v1),G(v2)
if __name__=='__main__':
 for tag,c in zip("abc",[17.14,17.55,17.85]):
    see(tag,c)


