import numpy as np
from scipy.special import betainc
from scipy.optimize import linprog
def optimize(M=9.2,T=1.45,step=.25,dx=.35,N=3,cut=.141,start=16,b=5.03,detail=False,dl=.001,hh=0):
 z=np.load('tmp/exploration/latest.npy')
 z=np.unique(z[z[:,0]<10.54],axis=0)
 p=np.array([0,1,2,3,4,5,6,0,1,7,2,3,4,8,5,6,9])
 assert len(p)==len(z)
 mask=np.sqrt(z[:,0]**2-p**2)<6
 z[mask,0]=np.hypot(5.335,p[mask])-dl
 z[mask,1]=np.hypot(5.335,p[mask])+dl
 mult=1+(p>0)
 t,x=np.array([(t,dx*j) for t in np.arange(T,4.01,step) for j in range(N+1) if (dx*j<.89*t and t+1.5*(dx*j)**2/t<3.8)]).T
 g=np.hypot(t,x)
 e=np.interp(g,[1.2,1.3,1.4,1.7,2.,2.3,2.9],[4,4.3,4.6,5.08,5.26,5.31,5.32])
 err=(t*4e-15+1.6*np.exp(-e*2*np.pi*t/g))*np.exp(8.65*t)
 n=len(t); tt=np.unique(t)
 ss=np.array([T,2.45,4.])
 R=np.array([6.0,3.5,2.23])
 Q=np.array([1,2,4,8,16,32,64,128,256,512,1024])
 obj=np.r_[err,err,mult,27,np.vstack([q*R**2/2*np.exp(q*np.array([.0164,.000023,.000000004])) for q in Q]).flatten()]
 K=len(obj)
 def basis(E,p):
  return np.exp(-(np.asarray(E).reshape(-1,1)-8.65)*t)*np.cos(np.asarray(p).reshape(-1,1)*x)
 def lift(g): return np.column_stack((g,-g,np.zeros((len(g),K-2*n))))
 def grid(e,N0):
  if N==0:N0=1
  return np.repeat(e,N0),np.tile(np.linspace(0,np.pi/dx,N0),len(e))
 def h(E,P):
  y=np.exp(-cut*(E-b))
  return 1/(1+np.exp(np.clip(1.6*P*(E-9.75),-80,80))) if P>=start else np.ones_like(y)
 def curve(m):
  p=np.arange(.0025,10,.005);E=np.hypot(p,m)
  H=np.prod([h(E,2**j) for j in range(2,16)],axis=0)
  return (H[:,None]*basis(E,p)).sum(axis=0)*.01
 l=[];rhs=[]
 def add(g,tar=0):
  l.append(g);rhs.append(np.broadcast_to(tar,len(g)))
 for r in np.linspace(0,1,3):
  g=lift(basis(z[:,0]*(1-r)+z[:,1]*r,p))
  g[:,2*n:2*n+len(z)]=-np.eye(len(z))
  add(g)
 E,P=grid(np.r_[np.arange(b,12,.07),np.arange(12,19,.22),np.arange(19,36,.7),80],13)
 g=lift(basis(E,P))
 add(-g*np.exp(T*(E[:,None]-8.65)))
 j=E>=10.54
 g=g[j]*np.exp(T*(E[j,None]-10.5));g[:,2*n+len(z)]=-1
 add(g)
 E,P=grid(np.r_[np.arange(2*b,11.5,.06),np.arange(11.5,16,.18),np.arange(16,35,.95),80],9)
 B=np.ones_like(E)
 for j,p0 in enumerate(Q):
  B*=h(E,p0)
  g=lift(basis(E,P)*B[:,None])
  g[:,2*n+len(z)+1+j*3:2*n+len(z)+4+j*3]=-np.exp(-(E[:,None]-10.5)*ss)
  add(g*np.exp(T*(E[:,None]-10.5)))
 ca=np.array([curve(m) for m in [5.335]])
 cb=np.array([curve(m) for m in np.arange(8.33,8.645,.04).tolist()+[8.645]])
 cc=np.array([curve(m) for m in np.arange(8.68,M,.05).tolist()+[M]])
 A=np.vstack(l+[lift(-ca),lift(-cb),lift(-cc)])
 A=np.column_stack((A,np.zeros((len(A),2))))
 A[len(A)-len(cc)-len(cb)-len(ca):len(A)-len(cc)-len(cb),-2]=1
 A[len(A)-len(cc)-len(cb):len(A)-len(cc),-1]=1
 Y=np.concatenate(rhs+[np.zeros(len(ca)+len(cb)),-np.ones(len(cc))])
 res=linprog(np.r_[obj,-1,-1],A_ub=A,b_ub=Y,options={'primal_feasibility_tolerance':1e-8})
 if not res.success:print(res.message);return
 w=res.x[:n]-res.x[n:2*n]
 print('M,T,step,dx,N',M,T,step,dx,N,'obj',res.fun,'err,A,B,tail,pairs=',err@abs(w),*res.x[-2:],res.x[2*n+len(z)]*27,obj[2*n+len(z)+1:]@res.x[2*n+len(z)+1:-2],flush=True)
 if detail:print(np.column_stack((t,x,w,err*abs(w))),res.x[2*n+len(z)+1:-2].reshape(-1,3))
 return t,x,w
if __name__=='__main__':
 for M in [9.1,9.3,9.5]:
  for start in [4,8,16]:
   for dl in [.001,.016]:
    optimize(M,1.25,.15,.4,0,dl=dl,start=start)
