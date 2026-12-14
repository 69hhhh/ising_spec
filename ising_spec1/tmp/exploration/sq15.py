from hlp import *
def sq(x,h=.2,dt=.05,co=1,lo=8.54,hi=8.693):
 t=np.arange(.05,4.65-2*h+.001,dt)
 n=len(t)
 def row(z):return np.exp(-np.outer(np.asarray(z)-m,t))*((1-np.exp(h*(a-z)))**2)[:,None]
 X=zn; E=zn[zn>=10.475]
 B=np.arange(8.58,8.6405,.0005); d=np.arange(lo,hi+.0005,.0005)
 y=(val(x,B))**2;z=val(x,d)**2
 def mat(y,b):
  return np.c_[y,-y,b]
 M=np.vstack([mat(-row(X)*X[:,None],np.tile([-1,0,0],(len(X),1))),mat(row(E)*E[:,None],np.tile([0,-1,0],(len(E),1))),mat(-row(B),np.zeros((len(B),3))),mat(row(d),np.c_[np.zeros((len(d),2)),-z])])
 C=np.r_[np.tile(np.exp(t*m),2)*(1+np.exp(h*a))**2*2.3e-19,.00089,.00114,co*.002]
 r=linprog(C*1e4,A_ub=M,b_ub=np.r_[np.zeros(len(X)+len(E)),-y,z],options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if not r.success:print(r.message);return
 u=r.x[:n]-r.x[n:2*n]
 print('h,dt',h,dt,'err',C[:n]@abs(u)+r.x[-3:-1]@C[-3:-1], 'rat',r.x[-1],'eps',r.x[-3:-1],flush=True)
 return t,u
if __name__=='__main__':
 for p in [1.e-12,3.e-13,1.e-13]:
  x=opt(p,.04,exp=4.)
  for h in [.20,.3,.35]:
   A=sq(x,h,dt=.10)
