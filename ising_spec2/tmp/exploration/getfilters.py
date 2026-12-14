from lower_lp import *
def sq(t,u,h=.2,dt=.05):
 s=np.arange(.05,4.65-2*h+.001,dt)
 n=len(s)
 def row(z):return pol(s,z)*((1-np.exp(h*(a-z)))**2)[:,None]
 X=z
 B=np.arange(8.619,8.6351,.0005); d=np.arange(8.54,8.6935,.0005)
 y=(pol(t,B)@u)**2;q=(pol(t,d)@u)**2
 def mat(y,b):return np.c_[y,-y,b]
 M=np.vstack([mat(-row(X)*X[:,None],np.tile([-1,0,0],(len(X),1))),mat(row(E)*E[:,None],np.tile([0,-1,0],(len(E),1))),mat(-row(B),np.zeros((len(B),3))),mat(row(d),np.c_[np.zeros((len(d),2)),-q])])
 C=np.r_[np.tile(np.exp(s*m),2)*(1+np.exp(h*a))**2*2.3e-19,.00061,.00114,.0034]
 r=linprog(C*1e4,A_ub=M,b_ub=np.r_[np.zeros(len(X)+len(E)),-y,q],options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if not r.success:raise ValueError(r.message)
 v=r.x[:n]-r.x[n:2*n]
 print('h,dt',h,dt,'err',C[:n]@abs(v)+r.x[-3:-1]@C[-3:-1], 'rat',r.x[-1],'eps',r.x[-3:-1],flush=True)
 return s,v
if __name__=='__main__':
 _,t,u,s,v=case(2.e-13,9,3.5,pr=True,W0=8)
 w,y=sq(t,u)
 Path('data/transition.json').write_text(json.dumps({'r':pack(t,u),'major':pack(s,v,9.11),'sq':pack(w,y)},indent=1))

