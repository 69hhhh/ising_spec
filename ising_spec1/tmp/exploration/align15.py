from hlp import *
def align(roots,h,scale,E0,cut,b1,b2,desired,dt=.05,target=0):
 # bound sign on plane and cylindrical
 t=np.arange(.05,4.65-len(roots)*h+.001,dt);n=len(t)
 def row(z):return np.exp(-np.outer(np.asarray(z)-E0,t))
 PP=np.prod(1+np.exp(h*np.array(roots)))
 def shape(z):return np.prod(1-np.exp(h*(np.asarray(roots)[None,:]-z[:,None])),axis=1)
 ep=zn if cut==0 else np.r_[np.arange(8.54,9.11,.006),zn]
 ec=zn[zn>=10.475] if cut==0 else ep
 def mat(z,dir1,bb):
  M=row(z)*(dir1*z*shape(z))[:,None]
  return np.c_[M,-M,np.tile(bb,(len(z),1))]
 E=np.array(desired)
 m=row(E)
 M=np.vstack((mat(ep,b1,[-1,0]),mat(ec,b2,[0,-1]),np.c_[-m,m,np.zeros((len(E),2))]))
 c=np.r_[np.tile(np.exp(t*E0),2)*PP*2.3e-19,.00114,.00114]
 r=linprog(c*scale,A_ub=M,b_ub=np.r_[np.zeros(len(ep)+len(ec)),-np.ones(len(E))],options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if not r.success:print(r.message);return
 u=r.x[:n]-r.x[n:2*n]
 print('h',h,'roots',len(roots),'sign',b1,b2,'cost',r.fun/scale,'yield',r.fun/scale/(.00191*h*(1-np.exp(-h*3.2))**2 if not cut else .0205*h),'eps',r.x[-2:],flush=True)
 return t,u*np.exp(t*(E0-mref))
mref=m
if __name__=='__main__':
 for h in [.15,.25,.4]:
  for d in [1,-1,0]:
   x=align([5.332,5.332,8.60],h,1e6,8.6,0,d or 1,-d or 1,[8.54,8.693])
   if x and h==.25:sv(x)
 for h in [.25,.4]:
  x=align([5.332],h,1e7,5.332,1,1,-1,[5.327,5.337])
  if x:sv(x)
