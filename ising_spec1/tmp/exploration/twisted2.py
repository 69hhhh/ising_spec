import numpy as np
from scipy.special import betainc
from scipy.optimize import linprog
def opt(M=9.2,T=1.25,step=.15,dx=.35,N=1,mode=0,dl=None,detail=False,dim=0,Emax=3.8,cut=.141,start=16,ls=0):
 B=np.loadtxt('tmp/gap_bands.txt')[:17]
 z=B[:,:2]/1e4
 p=np.array([0,1,2,3,4,5,6,0,1,7,2,3,4,8,5,9,6])
 mask=np.sqrt(z[:,0]**2-p**2)<6
 if dl is not None:
  z[mask,0]=np.hypot(5.335,p[mask])-dl
  z[mask,1]=np.hypot(5.335,p[mask])+dl
 mult=1+(p>0)
 t,x=np.array([(t,dx*j) for t in np.arange(T,Emax+.001,step) for j in range(N+1) if (dx*j<.86*t and t+1.5*(dx*j)**2/t<4.2)]).T
 g=np.hypot(t,x)
 e=np.interp(g,[.7,1.,1.25,1.4,1.7,2.,2.3,2.9],[2.3,3.6,4.15,4.6,5.08,5.26,5.31,5.32])
 err=(t*4e-15+1.6*np.exp(-e*2*np.pi*t/g))*np.exp(8.65*t)
 n=len(t)
 ss=np.array([T,2.,4.])
 R=np.array([5.72,3.6,2.181])
 Q=np.array([1,2,4,8,16,32,64,128,256,512,1024])
 obj=np.r_[err,err,mult,20,np.vstack([q*R**2/2*np.exp(q*np.array([.0164,.00021,.000000004])) for q in Q]).flatten()]
 K=len(obj)
 def basis(E,p):
  return np.exp(-(np.asarray(E).reshape(-1,1)-8.65)*t)*np.cos(np.asarray(p).reshape(-1,1)*x)
 def lift(g): return np.column_stack((g,-g,np.zeros((len(g),K-2*n))))
 def grid(e,N0):
  if N==0:N0=1
  return np.repeat(e,N0),np.tile(np.linspace(0,np.pi/dx,N0),len(e))
 def h(E,P):
  y=np.exp(-cut*(E-5.03))
  if ls: return 1/(1+np.exp(np.clip(ls*P*(E-9.86),-75,75))) if P>=start else np.ones_like(E)
  return betainc(3*P,3*P+1,y) if P>=start else np.ones_like(y)
 def curve(m):
  p=np.arange(.0025,10,.005);E=np.hypot(p,m)
  H=np.prod([h(E,2**j) for j in range(2,16)],axis=0)
  return (H[:,None]*basis(E,p)).sum(axis=0)*.01
 l=[];rhs=[]
 def add(g,tar=0):
  l.append(g);rhs.append(np.broadcast_to(tar,len(g)))
 for r in np.linspace(0,1,5):
  g=lift(basis(z[:,0]*(1-r)+z[:,1]*r,p))
  g[:,2*n:2*n+len(z)]=-np.eye(len(z))
  add(g)
 E,P=grid(np.r_[np.arange(5.03,12,.042),np.arange(12,19,.12),np.arange(19,36,.6),80],2+18*max(N-1,0))
 g=lift(basis(E,P))
 add(-g*np.exp(T*(E[:,None]-8.65)),-.000001)
 j=E>=10.575
 g=g[j]*np.exp(T*(E[j,None]-10.5));g[:,2*n+len(z)]=-1
 add(g)
 E,P=grid(np.r_[np.arange(10.06,11.5,.03),np.arange(11.5,16,.08),np.arange(16,35,.65),80],2+10*max(0,N-1))
 B=np.ones_like(E)
 for j,p0 in enumerate(Q):
  B*=h(E,p0)
  g=lift(basis(E,P)*B[:,None])
  g[:,2*n+len(z)+1+j*3:2*n+len(z)+4+j*3]=-np.exp(-(E[:,None]-10.5)*ss)
  add(g*np.exp(T*(E[:,None]-10.5)))
 ca=np.array([curve(m) for m in ([5.335] if dl is not None else np.linspace(5.32729,5.33658,3))])
 cb=np.array([curve(m) for m in np.arange(8.385,8.638,.04).tolist()+[8.638]]) if not mode else np.empty((0,n))
 cc=np.array([curve(m) for m in np.arange(8.78 if not mode else 8.385,M,.05).tolist()+[M]])
 A=np.vstack(l+[lift(-ca),lift(-cb),lift(-cc)])
 A=np.column_stack((A,np.zeros((len(A),2))))
 A[len(A)-len(cc)-len(cb)-len(ca):len(A)-len(cc)-len(cb),-2]=1
 A[len(A)-len(cc)-len(cb):len(A)-len(cc),-1]=1
 Y=np.concatenate(rhs+[np.zeros(len(ca)+len(cb)),-np.ones(len(cc))])
 res=linprog(np.r_[obj,-1,0 if mode else -1],A_ub=A,b_ub=Y,options={'primal_feasibility_tolerance':1e-8})
 if not res.success:print(res.message);return
 w=res.x[:n]-res.x[n:2*n]
 print('M,T,step,dx,N',M,T,step,dx,N,'obj',round(res.fun,6),'err,A,B,tail,pairs=',*[round(i,6) for i in [err@abs(w),*res.x[-2:],res.x[2*n+len(z)]*20,obj[2*n+len(z)+1:]@res.x[2*n+len(z)+1:-2]]],flush=True)
 if detail:print(np.column_stack((t,x,w,err*abs(w))),res.x[2*n+len(z)+1:-2].reshape(-1,3))
 return t,x,w
if __name__=='__main__':
 for mode in [1,0]:
  for n in [0,1,2]:
   for dx in ([.45] if n!=1 else [.35,.55,.75]):
    opt(8.53 if mode else 9.1,N=n,dx=dx,mode=mode)

