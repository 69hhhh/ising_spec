import numpy as np
from scipy.special import betainc
from scipy.optimize import linprog
from math import pi
def test(M=8.92, K=1.05,pmax=0,per=.18,dp=.4,dd=.04,C=100, T=.95):
 z=np.load("tmp/exploration/trace_bounds.npy")
 idx=np.where(z[:,0]<10.5)[0]
 Z=z[idx]
 P=np.r_[0,0,np.repeat(np.arange(1,7),4),np.repeat(np.arange(7,10),2)]
 t=np.arange(T,3.91,.19)
 t=np.repeat(t,pmax+1); k=np.tile(np.arange(pmax+1)*per,int(len(t)/(pmax+1)))
 rr=np.hypot(t,k)
 err=1e-14*(np.exp((1-t/rr)*33)+1)*np.exp(np.maximum(0,1.95-rr)*3)
 # unknown weights x_j norm at E=5
 d=np.exp(t*8.75); n=len(t); f=np.r_[err*d,err*d,np.ones(len(Z)),C]
 N=np.size(f)
 def basis(e,p=0):
  e=np.array(e).reshape(-1,1)
  return np.exp(-(e-8.75)*t)*np.cos(np.asarray(p).reshape(-1,1)*k)
 def grow(X):
  return np.column_stack((X,-X,np.zeros((len(X),N-2*n))))
 l=[]; y=[]
 def add(A,b):
  l.append(A); y.append(np.broadcast_to(b,len(A)))
 for x in np.linspace(0,1,3):
  g=grow(basis(Z[:,0]*(1-x)+Z[:,1]*x,P))
  g[:,2*n:-1]=-np.eye(len(Z))
  add(g,0)
 e=np.r_[np.arange(4.95,12.01,dd),np.arange(12.1,18,.15),np.arange(18,40,.5)]
 p=np.arange(0,pi/per+.1,dp) if pmax else [0]
 e,p=np.meshgrid(e,p)
 e=e.flatten();p=p.flatten()
 g=grow(basis(e,p))
 add(-g*np.exp((e[:,None]-8.75)*T),0)
 j=e>=10.47
 g=g[j]*np.exp(K*(e[j,None]-10.5));g[:,-1]=-1
 add(g,0)
 def curve(m):
  p=np.arange(0.01,10,.02)
  e=np.hypot(p,m)
  x=np.exp(-.135*(e-4.99))
  H=np.prod([betainc(3*P,3*P+1,x) for P in 2**np.arange(4,14)],axis=0)
  return (H[:,None]*basis(e,p)).sum(axis=0)*.04
 # keep A induced linear objective capped 
 q=np.array([curve(m) for m in [5.31,5.34,5.37]])
 # need upper < lower all A + twice B. minimize upper minus minimum A with min B=1,
 # A lower var subtracted from obj
 gs=grow(-q)
 fin=np.vstack(l+[grow(-np.array([curve(m) for m in np.arange(7.7,M+.001,.1).tolist()+[M]])),gs])
 rhs=np.concatenate(y+[-np.ones(len(fin)-len(gs)-sum(map(len,l))),np.zeros(len(gs))])
 fin=np.column_stack((fin,np.r_[np.zeros(len(fin)-len(gs)),np.ones(len(gs))]))
 R=linprog(np.r_[f,-1],A_ub=fin,b_ub=rhs,bounds=(0,None),options={'primal_feasibility_tolerance':1e-8})
 if not R.success:print(R.message);return
 w=R.x[:n]-R.x[n:2*n]
 print('cap',M,'pmax',pmax,'C',C,'t',T,'res',R.fun,'err,A,tail=',err@(abs(w)*d),R.x[-1],R.x[-2]*C,'curve', [round(curve(m)@w,4) for m in [7.7,8.6,8.9,9.15]])
 return t,k,w
if __name__=='__main__':
 for p in [0,2,4]:
  test(pmax=p,dp=.7,dd=.06)



