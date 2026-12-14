import numpy as np
from scipy.optimize import linprog
from scipy.fft import dct
from scipy.special import comb
def solve(P=4,n=13,C=10.63,p=4,d=5,t=.196,h=.195,lp=2e-5,scale=.005,off=.05,dt=.025,alpha=.38,detail=False,kmax=5,diag=0):
 m=8.33;a=5.335
 T=np.arange(off,1.451,dt);N=len(T)
 l=np.exp(-(C-m)*t)
 def pref(E):return np.exp(-h*(E-m))*(1-np.exp(-alpha*(E-a)))
 def u(E):
  z=np.exp(-(E-m)*t)
  x=((z-l)/(1-l)).clip(min=0)
  return (pref(E)*x**p)[:,None]*np.polynomial.chebyshev.chebvander(2*x-1,d)
 def G(E):return np.exp(-np.outer(E,T))
 def w(E,P):return np.sqrt(E*(E/9+.09*P))
 D=4096
 x=np.cos((np.arange(D)+.5)*np.pi/D)
 cheb=dct(u(m-np.log((1+x)/2)/t),axis=0)/D;cheb[0]*=.5
 z=np.unique(np.r_[np.arange(m,14,.025),np.arange(14,23,.06),np.arange(23,46,.2),np.arange(46,125,1),np.arange(125,300,3),10.54,10.58,10.64,8.6175,8.6489])
 X=np.polynomial.chebyshev.chebvander(2*np.exp(-t*(z-m))-1,n*2**kmax)*pref(z)[:,None]
 # objective units 1e-4; each right multiplier plus correction, small tail collective limit
 rows=[];c=[];rhs=[]
 def add(g,v,lim=0.):
  rows.append(g);c.append(v);rhs.append(lim)
 k=z>=10.54
 add(np.c_[G(z[k]),np.zeros((k.sum(),d+1))]*w(z[k],1)[:,None],16.)
 a0=0
 for i in range(kmax+1):
  j=n*2**i
  Q=X[:,a0:j+1]@cheb[a0:j+1]
  a0=j+1
  PP=P*2**i
  if i==0:
   q=np.c_[G(z),-Q]
  else:
   q=np.c_[np.zeros((len(z),N)),Q]
  add(q*w(z,PP)[:,None],np.sqrt(.023*(.6+.09*PP)*.00161)*1e4)
 # penalize derivatives at 5.335, tail
 add(np.c_[G([a])*(-T),np.zeros((1,d+1))],.0001+diag)
 add(np.c_[np.zeros((d+1,N)),np.eye(d+1)],.005)
 R=[];b=[]
 for i,y in enumerate(rows):
  r=np.r_[y,-y]
  j=np.zeros((len(r),len(rows)));j[:,i]=-1
  R.append(np.c_[r[:,:N],-r[:,:N],r[:,N:],j]);b.extend([rhs[i]]*len(r))
 v=G([a,8.633])
 e=np.c_[v,-v,np.zeros((2,d+1+len(c)))]
 r=linprog(np.r_[lp*np.ones(2*N),np.zeros(d+1),c],A_ub=np.vstack(R),b_ub=b,A_eq=e,b_eq=[0,1],bounds=[(0,None)]*(2*N)+[(None,None)]*(d+1)+[(0,None)]*len(c),options={'primal_feasibility_tolerance':3e-9,'dual_feasibility_tolerance':1e-9})
 if not r.success:print(r.message);return
 g=r.x[:N]-r.x[N:2*N];b=r.x[2*N:2*N+d+1];pen=r.x[2*N+d+1:]*c
 print('settings',P,n,C,p,d,t,h,alpha,'objective',round(r.fun,4),'g',int(sum(abs(g))),'errors',np.round(pen,4),'der',round(-float((G([a])*T)@g),4),'maxb',round(max(abs(b)),4),flush=True)
 if detail:
  for z0 in np.c_[T,g][abs(g)>1e-8]:print(round(z0[0],5),'%.12f'%z0[1])
  print(list(map(float,b)))
  print('cheb',np.round(cheb[:22]@b,7))
  print('g',G([5.322,5.349,8.6175,8.6489,10.54,10.64])@g)
 return g,b
if __name__=='__main__':
 for P,n in [(2,6),(4,14),(8,30)]:
  for p in [3,4,5]:
   solve(P,n,p=p,alpha=.7,d=4,lp=1.65e-5,detail=(P==4 and p==4),kmax=4)

