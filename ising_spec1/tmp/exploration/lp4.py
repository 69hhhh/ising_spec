import numpy as np
from scipy.special import betainc
from scipy.optimize import linprog
def test(M=9.15,T=1.4,step=.175,cut=.142,start=8,center=5.03,pole=8.65,noise=1.,extra=False):
 z=np.load("tmp/exploration/latest.npy")
 z=z[z[:,0]<10.54][::1]
 Z,mults=np.unique(z,axis=0,return_counts=True)
 t=np.arange(T,4.27,step)
 err=1e-14*(np.exp(np.maximum(0,1.9-t)*3)+t/2)*noise
 d=np.exp(t*8.65); n=len(t)
 Pset=[1,2,4,8,16,32,64,128,256,512,1024]
 ss=np.array([T,2.45,4.])
 r=np.array([5.1,3.29,2.25])
 if T<1.4:r[0]=6.
 f=np.r_[err*d,err*d,mults,25,[p*r**2/2*np.exp(p*.003) for p in Pset][0]]
 f=np.r_[f[:-3],np.vstack([p*r**2/2*np.exp(p*np.array([.004,.00002,.00000001])) for p in Pset]).flatten()]
 N=len(f)
 def basis(e):
  return np.exp(-(np.array(e).reshape(-1,1)-8.65)*t)
 def grow(X):
  return np.column_stack((X,-X,np.zeros((len(X),N-2*n))))
 l=[];y=[]
 def add(A,b):
  l.append(A); y.append(np.broadcast_to(b,len(A)))
 for x in np.linspace(0,1,6):
  g=grow(basis(Z[:,0]*(1-x)+Z[:,1]*x))
  g[:,2*n:2*n+len(Z)]=-np.eye(len(Z))
  add(g,0)
 e=np.r_[np.arange(center,12.01,.018),np.arange(12.01,18,.05),np.arange(18,38,.3),100.]
 g=grow(basis(e))
 add(-g*np.exp((e[:,None]-8.65)*T),0)
 j=e>=10.55
 g=g[j]*np.exp(T*(e[j,None]-10.5));g[:,2*n+len(Z)]=-1
 add(g,0)
 def h(E,P):
  x=np.exp(-cut*(E-center))
  return betainc(3*P,3*P+1,x) if P>=start else np.ones_like(x)
 E=np.r_[np.arange(center*2,11.6,.02),np.arange(11.6,16,.1),np.arange(16,35,.5),100.]
 B=np.ones_like(E)
 for j,P in enumerate(Pset):
  B*=h(E,P)
  g=grow(basis(E)*B[:,None])
  g[:,2*n+len(Z)+1+j*3:2*n+len(Z)+4+j*3]=-np.exp(-(E[:,None]-10.5)*ss)
  add(g*np.exp(T*(E[:,None]-10.5)),0)
 def curve(m):
  p=np.arange(.005,10,.01); e=np.hypot(p,m)
  H=np.prod([h(e,2**j) for j in range(2,16)],axis=0)
  return (H[:,None]*basis(e)).sum(axis=0)*.02
 q=np.array([curve(m) for m in np.arange(5.31,5.341,.005)])
 gs=grow(-q)
 # min (min{cost(A)} + min{2 cost(C), cost(C)+2 cost(B)}) > U
 c1=np.array([curve(m) for m in np.arange(7.7,pole,.05).tolist()+[pole]])
 c2=np.array([curve(m) for m in np.arange(pole,M,.05).tolist()+[M]])
 b=np.vstack((c1*2,c1[-1]+2*c2,c1+2*c2[-1]))
 fin=np.vstack(l+[grow(-b),gs])
 rhs=np.concatenate(y+[-np.ones(len(b)),np.zeros(len(gs))])
 fin=np.column_stack((fin,np.r_[np.zeros(len(fin)-len(gs)),np.ones(len(gs))]))
 R=linprog(np.r_[f,-1],A_ub=fin,b_ub=rhs,bounds=(0,None),options={'primal_feasibility_tolerance':1e-8})
 if not R.success:print(R.message);return
 w=R.x[:n]-R.x[n:2*n]
 print('cap',M,'T,step',T,step,'res',R.fun,'err,A,tail,pairs=',err@(abs(w)*d),R.x[-1],R.x[2*n+len(Z)]*25,f[2*n+len(Z)+1:]@R.x[2*n+len(Z)+1:-1],'curve', [float(round(curve(m)@w,4)) for m in [7.7,8.65,8.9,9.15]],flush=True)
 if extra:print(t,w,R.x[2*n+len(Z)+1:-1].reshape(-1,3))
 return t,w
if __name__=='__main__':
 for M in [9.15,9.05,8.95]:
  for T in [1.2,1.4,1.6]:
   test(M=M,T=T)
