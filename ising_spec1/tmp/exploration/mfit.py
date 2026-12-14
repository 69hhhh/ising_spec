from hbound import *
import json
from scipy.linalg import eigh
import sys,mpmath as mp
mp.mp.dps=75
def read(n):
 D=json.loads(Path('tmp/exploration/g'+str(n)+'.json').read_text())
 words=[tuple(w) for w in D['words']]
 g=mp.matrix([[mp.mpf(i) for i in w] for w in D['g']])
 h=mp.matrix([[mp.mpf(i) for i in w] for w in D['h']]) if 'h' in D else None
 scal={s:g[0,i]/mp.mpf('.944') if s!=7 else mp.mpf('.72478146') for i,(s,) in [(i,w) for i,w in enumerate(words) if len(w)==1]}
 B=mp.diag([1/mp.fprod(scal[i] for i in w) for w in words])
 return words,scal,B*g*B,B*h*B if h is not None else None
def inv(g):
 return np.array((mp.inverse(mp.cholesky(g)).T).tolist(),float)
def exps(n):
 words,scal,g,h=read(n)
 if h is not None:
  r=mp.inverse(mp.cholesky(g)).T
  w,V=mp.eigsy(r.T*h*r)
  print([float(mp.sqrt(w[i]*mp.mpf('5.8893'))) for i in range(min(len(w),8))])
  vec=(g*r*V)
  print([float(vec[0,i]) for i in range(min(len(w),8))])
  for s in scal:
   print('v',s,float(scal[s]),[float(vec[words.index((s,)),i]/vec[0,i]) for i in range(min(len(w),5))])
  return
 for s in scal:
  print('v',s,float(scal[s]),[float(g[words.index((s,)),j]/g[0,j]) for j in range(0,5)])
 print('condition',abs(inv(g)).max())
if __name__=='__main__':exps(int(sys.argv[1]))


from scipy.optimize import least_squares
def optimize(n,mode=0,verbose=0):
 words,scal,g,h=read(n)
 K=np.array([[w.count(s) for s in scal] for w in words])
 B=inv(g)
 def v(t):return np.prod(np.longdouble(t)[None,:]**K,axis=1)
 B1=np.array(B,np.longdouble)
 def dv(t):return (v(t)[:,None]*K/np.longdouble(t)[None,:]).T
 def func(t):return np.array(v(t)@B1,float)
 def jac(t):return np.array((dv(t)@B1).T,float)
 if mode==0:
  x0=np.array([1,.99896,.9995,.99964,.99968,.99975,.9998])[:len(scal)]
 else:
  x0=np.array([2*np.cos(s*pi/5)*((1+sqrt(5))/2)**(-s) for s in scal])*np.array([1,.99896,.9995,.99964,.99968,.99975,.9998])[:len(scal)]
 t=x0
 for k in range(4):
  I=np.where(np.arange(len(words))<len(words))[0] if k==3 else [i for i,w in enumerate(words) if len(w)<=1 or max(w)<=[7,11,13][k]]
  prev=B1
  B1=np.zeros((len(words),len(I)),np.longdouble)
  g0=mp.matrix([[g[int(i),int(j)] for j in I] for i in I])
  B1[I]=inv(g0)
  r=least_squares(func,t,jac,x_scale='jac',xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=200)
  t=r.x
  if verbose:print('opt',k,r.cost*2,repr(t))
  B1=prev
 if verbose:print('suggest precision',np.sqrt(np.sum(np.linalg.pinv(jac(t))**2,axis=1)),func(t))
 return t
def solve(n,rep=0,includeB=0):
 words,scal,g,h=read(n)
 K=np.array([[w.count(s) for s in scal] for w in words])
 t=optimize(n,0,rep)
 b=optimize(n,1,rep)
 d=(np.arange(.5,2000)/2000*pi)
 r0=np.longdouble((1+np.sin(d/2))/2)
 u=1
 vals=np.stack([r0**s+(1-r0)**s for s in scal],axis=1)*t
 def v(t):return np.prod(np.longdouble(t)[:,None,:]**K,axis=-1)
 y=v(vals);M=np.eye(len(words))
 for k in range(0,2):
  B=np.asarray([[np.longdouble(str(i)) for i in row] for row in mp.inverse(mp.cholesky(g)).T.tolist()],np.longdouble)
  X=np.array(y@B,float);Y=np.array(v(np.stack([t,b]))@B,float)
  if k:
   M-=Y.T@np.diag([.92989,.0207])@Y
   if np.min(np.linalg.eigvalsh(M))<0:return
   X=X@np.linalg.inv(np.linalg.cholesky(M).T)
  ncols=len(words)
  print('maxes',n,k,np.linalg.norm(Y,axis=1),np.quantile(np.linalg.norm(X,axis=1),[0,.1,.3,.5,.7,.9,1]))
  def g0(x):
   z=x.reshape(ncols,-1)
   d=X@z;u=np.sum(d*d,axis=1)
   return -np.mean(np.log(u))+np.log(x@x),-2*(X.T@(d/u[:,None])/len(u)).ravel()+2*x/(x@x)
  x0=np.eye(ncols)
  r=minimize(g0,x0.ravel(),jac=True,method='L-BFGS-B',options={'ftol':1e-13,'gtol':1e-11,'maxiter':1000})
  print('geometric bound',exp(-r.fun),.5*exp(r.fun),sqrt(.5*exp(r.fun)/(3*pi/32)))
if __name__=='__main__':solve(int(sys.argv[1]),1)

