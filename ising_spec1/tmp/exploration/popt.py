import numpy as np
from scipy.special import betainc
from scipy.optimize import linprog
def opt(M=9.1,dx=.45,mode=0,detail=False,lower=1e-6,cap=3.5,phi=.141,new=0):
 B=np.loadtxt('tmp/gap_bands.txt')[:17]; z=B[:,:2]/1e4
 p=np.array([0,1,2,3,4,5,6,0,1,7,2,3,4,8,5,9,6]); mult=1+(p>0)
 s=np.arange(1.25,cap+.01,.15)
 t=np.tile(s,3); j=np.repeat(np.arange(3),len(s));x=dx*j
 g=np.hypot(t,x)
 e=np.interp(g,[.7,1.,1.25,1.4,1.7,2.,2.3,2.9],[2.3,3.6,4.15,4.6,5.08,5.26,5.31,5.32])
 err=(t*4e-15+1.6*np.exp(-e*2*np.pi*t/g))*np.exp(8.65*t)
 n=len(t)
 def h(e,P):return betainc(3*P,3*P+1,np.exp(-phi*(e-5.03)))
 tot=0;H0=1
 for P in 2**np.arange(4,14):
  if P>16:H0*=h(10.06,P)
  tot+=P*H0
 obj=np.r_[err,err,mult,15,7.5*5.72**2*1.10,7.5*2.181**2,tot/2*2.181**2]
 K=len(obj)
 def basis(E,p):
  return np.exp(-(np.asarray(E).reshape(-1,1)-8.65)*t)*np.cos(np.asarray(p).reshape(-1,1)*x)
 def lift(g): return np.column_stack((g,-g,np.zeros((len(g),K-2*n))))
 def curve(m):
  p=np.arange(.0025,10,.005);E=np.hypot(p,m)
  H=np.prod([h(E,2**j) for j in range(4,16)],axis=0)
  return (H[:,None]*basis(E,p)).sum(axis=0)*.01
 l=[];rhs=[]
 def add(g,tar=0):
  l.append(g);rhs.append(np.broadcast_to(tar,len(g)))
 for r in np.linspace(0,1,5):
  g=lift(basis(z[:,0]*(1-r)+z[:,1]*r,p))
  g[:,2*n:2*n+len(z)]=-np.eye(len(z))
  add(g)
 def con(E,c,i):
  p=np.arccos(np.clip(c,-1.,1.))/dx
  g=lift(basis(E,p))*np.exp(1.25*(E[:,None]-8.65))
  if i==0:add(-g,-lower)
  elif i==1:
   g[:,-4]=-np.exp(1.25*1.85)
   add(g)
  elif i==2:
   g[:,-3]=-np.exp(1.25*1.85)
   g[:,-2]=-np.exp(1.25*1.85-2.75*(E-10.5));add(g)
  elif i==3:
   g*=h(E,16)[:,None]
   g[:,-1]=-np.exp(1.25*1.85-2.75*(E-10.5))
   add(g*1e3)
 E0=np.r_[np.arange(5.03,11.5,.099),np.arange(11.5,15,.2),np.arange(15,27,.66),np.arange(27,60,2.),140.]
 E1=np.r_[10.575,np.arange(10.58,13,.12),np.arange(13,25,.5),np.arange(25,60,2),140.]
 E2=np.r_[10.06,np.arange(10.12,13,.1),np.arange(13,25,.5),np.arange(25,60,2),140.]
 for i,E in enumerate([E0,E1,E2,E2[E2<=13.5]]):
  con(np.repeat(E,5),np.tile(np.linspace(-1,1,5),len(E)),i)
 ca=np.array([curve(m) for m in np.linspace(5.32729,5.33658,4)])
 cb=np.array([curve(m) for m in np.arange(8.385,8.638,.04).tolist()+[8.638]]) if not mode else np.empty((0,n))
 cc=np.array([curve(m) for m in np.arange(8.78 if not mode else 8.385,M,.05).tolist()+[M]])
 bds=[(0,None)]*K+[(0,None)]*2
 for iteration in range(30):
  A=np.vstack(l+[lift(-ca),lift(-cb),lift(-cc)])
  A=np.column_stack((A,np.zeros((len(A),2))))
  A[len(A)-len(cc)-len(cb)-len(ca):len(A)-len(cc)-len(cb),-2]=1
  A[len(A)-len(cc)-len(cb):len(A)-len(cc),-1]=1
  Y=np.concatenate(rhs+[np.zeros(len(ca)+len(cb)),-np.ones(len(cc))])
  res=linprog(np.r_[obj,-1,0 if mode else -1],A_ub=A,b_ub=Y,bounds=bds,options={'primal_feasibility_tolerance':1e-8})
  if not res.success:print(res.message);return
  w=res.x[:n]-res.x[n:2*n]
  E=np.r_[np.arange(5.03,12,.001),np.arange(12,25,.01),np.arange(25,65,.05),130.]
  u,v,r=w.reshape(3,-1)@np.exp(-np.outer(s-1.25,E-8.65))
  y,early1,early2,late=res.x[K-4:K]
  co=np.exp(1.25*1.85)
  errmin=np.zeros(4);added=0
  for i in range(4):
   c=np.where((r if i==0 else -r)>0,np.clip(-v/(4*r+1e-200),-1,1),np.sign(-v if i==0 else v))
   val=u+c*v+(2*c**2-1)*r
   if i==0:margin=val-lower
   elif i==1:margin=np.where(E>=10.57499,y*co-val,1)
   elif i==2:margin=np.where(E>=10.05999,(early1+early2*np.exp(-2.75*(E-10.5)))*co-val,1)
   else:margin=np.where((E>=10.05999)&(E<14),late*co-val*h(E,16)*np.exp(2.75*(E-10.5)),1)
   where=np.flatnonzero((margin<(-2e-8))&(margin<=np.roll(margin,1))&(margin<=np.roll(margin,-1)))
   errmin[i]=margin.min()
   if len(where):con(E[where],c[where],i);added+=len(where)
  if not added:break
 print('M,dx,iter',M,dx,iteration,'obj',round(res.fun,6),'err,A,B,tail,pairs=',*[round(i,7) for i in [err@abs(w),*res.x[-2:],y*15,obj[-3:]@res.x[K-3:K]]],errmin,flush=True)
 if detail:print(w.reshape(3,-1),obj[-4:],res.x[K-4:K])
 return w.reshape(3,-1),obj,res.x[K-4:K],res.fun
if __name__=='__main__':
 for dx in [.4,.45,.5,.55]:
  for mode in [0,1]:
   a=opt(8.55 if mode else 9.05,dx=dx,mode=mode)
   if a:np.savez('tmp/exploration/sel%.2f_%d.npz'%(dx,mode),w=a[0],bounds=a[2])
