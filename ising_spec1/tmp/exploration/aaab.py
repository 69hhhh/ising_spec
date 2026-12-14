from mfit import *
from dualc import phi
def sysmat(n=40):
 words,scal,g,_=read(n)
 B=mp.inverse(mp.cholesky(g))
 S=list(scal)
 t=optimize(n,0,0)
 v=mp.matrix(list(t))
 for k in range(20):
  y=mp.matrix([mp.fprod(v[S.index(i)] for i in w) for w in words])
  D=mp.matrix([[y[i]*w.count(s)/v[j] for j,s in enumerate(S)] for i,w in enumerate(words)])
  Z=B*D;w=B*y;cov=(Z.T*Z)**-1
  step=cov*Z.T*w
  if mp.norm(step)<1e-45:break
  v-=step
 print('norm',mp.nstr(mp.norm(w),6))
 def P(m):
  return B*mp.matrix([mp.fprod(m[i] for i in w) for w in words])
 ax={s:v[j] for j,s in enumerate(S)}
 bx={s:v[j]*2*mp.cos(s*mp.pi/5)/phi**s for j,s in enumerate(S)}
 def arr(y):return np.array(y.tolist(),float).ravel()
 M=np.stack([arr(P(x)) for x in [ax,bx]])
 T=np.linalg.inv(np.linalg.cholesky(np.eye(len(words))-M.T@np.diag([.929895,.0207])@M).T)
 def pval(t,b):
  return P({s:ax[s]*t**s+(bx if b else ax)[s]*(1-t)**s for s in S})
 # compute polynomial in the lightfront fraction
 m=39
 def conv(b):
  h=mp.matrix([[(1+mp.cos((i+mp.mpf('.5'))*mp.pi/m))/2] for i in range(m)])
  data=mp.matrix([list(pval(t,b)) for t in h])
  coef=mp.matrix([[mp.cos((i+mp.mpf('.5'))*mp.pi*j/m)*(2 if j else 1)/m for i in range(m)] for j in range(m)])
  return np.array((coef*data).tolist(),float)@T
 return conv
def run(n=40):
 conv=sysmat(n)
 for mode in range(2):
  u=float(phi) if mode else 1.
  r=((1-u)/(1+u))**2
  z0=z(r)
  coef=conv(mode)
  d=(np.arange(.5,2000)/2000*pi)
  c=np.cos(d/2)
  Y=(1+u)**2/c**2
  p=(1-u*u)/Y;v=np.sqrt(1-r*c**2)*np.sin(d/2)
  V=np.polynomial.chebyshev.chebvander(np.r_[p+v,p-v],38)@coef
  X=np.reshape(V,(2,len(d),-1)).transpose(1,0,2)/sqrt(2)
  print(mode,'norms',np.quantile(np.linalg.norm(X.reshape(len(d),-1),axis=1),[0,.1,.3,.5,.7,.9,1]))
  ncols=X.shape[2]
  h=(1-z0**2)/(1-2*z0*np.cos(d)+z0**2)
  def g0(x):
   Z=x.reshape(ncols,-1)
   D=X@Z;U=np.sum(D*D,axis=(1,2))
   return -np.mean(h*np.log(U))+np.log(x@x),-2*np.einsum('ijk,ijl->kl',X,D*(h/U)[:,None,None],optimize=True).ravel()/len(U)+2*x/(x@x)
  x0=np.linalg.eigh(np.einsum('ijk,ijl->kl',X,X))[1][:,-4:]
  a=minimize(g0,x0.ravel(),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'gtol':1e-10,'maxiter':1300})
  geom=exp(-a.fun);Z=a.x.reshape(ncols,-1);U=np.sum((X@Z)**2,axis=(1,2))/(a.x@a.x)
  rr=24*pi/(1+u)**4/(2-mode)*c**3/np.sqrt(1-r*c*c)
  O=exp(np.mean(h*np.log(rr*U)))
  print('geom bound',geom,'rms',sqrt(0.5/(O*(1-z0**2))),'slope',np.mean(np.cos(d)*np.log(rr*U)),flush=True)
  if mode:
   bound=sqrt(0.5/(O*(1-z0**2)))/z0
   for M in [1,1.618,1.989,2.405]:
    zn=z(M*M/(1+u)**2)
    print(M,'b',bound,'factor',(zn-z0)/(1-z0*zn))
    bound*=(1-z0*zn)/(zn-z0)
  else:
   for i in [0,.07179677,.2596,.81]:
    if i:print('aa',i,'der correction',1/i-i)
if __name__=='__main__':run(int(sys.argv[1]))

