import numpy as np
from scipy.optimize import linprog
m=8.633;a=5.332
def W(e,p):return np.sqrt(e*(e/9+.09*p))
def val(x,e):
 t,u=x
 return np.exp(-np.outer(np.array(e)-m,t))@u
def sv(x):
 t,u=x
 print({round(q*40):format(v*np.exp(q*m),'.18f') for q,v in zip(t,u) if abs(v)>1e-13})
def g(lp=1.e-7,tail=8.58,dep=0,off=5.332,target=1,N=80):
 # minimize tail plus penalty*norm
 b=m if target==2 else off
 t=np.arange(2,N+1,2)/40
 n=len(t)
 z=np.r_[np.arange(tail,15,.01),np.arange(15,25,.05),np.arange(25,60,.2),np.arange(60,180,.65),np.arange(180,500,3)]
 def row(z):return np.exp(-np.outer(np.asarray(z)-b,t))
 Z=row(z)*W(z,3.1)[:,None]
 L=np.r_[Z,-Z]
 y=row(b)
 if target==2:y=np.vstack([y,row(a)])
 r=linprog(np.r_[np.tile(lp*np.exp(b*t),2),1],A_ub=np.c_[L,-L,-np.ones(len(L))],b_ub=np.zeros(len(L)),A_eq=np.c_[y,-y,np.zeros(len(y))],b_eq=[1]+[0]*(target-1),options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-9})
 if not r.success:print(r.message);return
 x=(t,(r.x[:n]-r.x[n:2*n])*np.exp(t*(b-m)))
 print('glp',lp,'tail',tail,'eff',r.x[-1],'norm',sum(abs(x[1])*np.exp(m*t)),flush=True)
 return x
zn=np.r_[np.arange(9.11,10.475,.005),np.arange(10.475,13,.012),np.arange(13,20,.04),np.arange(20,50,.15),np.arange(50,120,.4),np.arange(120,500,2)]
def opt(lp=3.e-12,phi=.2,curv=.07,exp=3.4,step=.05):
 # r=A=0, r(m)=1, |Wr|<=weighted cap; LP minimize sum squared cost
 t=np.arange(.05,3.4+1.e-5,step);n=len(t)
 def row(z):return np.exp(-np.outer(np.asarray(z)-m,t))
 Z=row(zn)*W(zn,4)[:,None]
 Q=1+phi*100*(np.maximum(0,(10.475-zn)/1.365))**exp
 L=np.r_[Z,-Z]
 y=np.r_[row(m),row(a)]
 r=linprog(np.r_[np.tile(lp*np.exp(m*t),2),1],A_ub=np.c_[L,-L,-np.tile(Q,2)],b_ub=np.zeros(len(L)),A_eq=np.c_[y,-y,[0,0]],b_eq=[1,0],options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-9})
 if not r.success:print(r.message);return
 x=(t,r.x[:n]-r.x[n:2*n])
 print('opt',lp,phi,exp,'eff',r.x[-1],'norm',sum(abs(x[1])*np.exp(m*t)),'wr',val(x,[9.11,9.4,9.6,9.9,10.1,10.3,10.4])*3.7,'A/B',val(x,[5.328,8.54,8.583,8.637,8.693]),flush=True)
 return x
def major(x,h=.25,dt=.05,t1=4.63):
 # L(E)=Q times 4 factors e near threshold. y = weighted C
 t=np.arange(.05,t1-4*h+1.e-6,dt);n=len(t)
 def row(z):return np.exp(-np.outer(np.asarray(z)-9.11,t))
 def prod(z,hi):return np.prod(1-np.exp(h*(np.array([5.327,5.327,8.583,8.54] if hi else [5.337,5.337,8.638,8.693])[None,:]-z[:,None])),axis=1)
 X=zn; E=zn[zn>=10.475]
 y=(W(X,4)*val(x,X))**2
 def mat(z,hi,dir1,bb):
  M=row(z)*(dir1*z*prod(z,hi))[:,None]
  return np.c_[M,-M,np.tile(bb,(len(z),1))]
 M=np.vstack([mat(X,i,-1,[-1,0]) for i in [0,1]]+[mat(E,i,1,[0,-1]) for i in [0,1]])
 c=np.r_[np.tile(np.exp(t*9.11),2)*np.prod(1+np.exp(h*np.array([5.337,5.337,8.638,8.693])))*2.3e-19,.00089,.00114]
 r=linprog(c*1e6,A_ub=M,b_ub=np.r_[-y,-y,np.zeros(2*len(E))]*1e4,options={'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-10})
 if not r.success:print(r.message);return
 u=r.x[:n]-r.x[n:2*n]
 print('major h',h,'norm',np.sum(c[:n]*abs(u))*1e-4,'cost',r.fun*1e-10,'yield',.15*np.sqrt(r.fun)*1e-5,'eps',r.x[-2:]*1e-4,flush=True)
 return t,u*np.exp(t*(9.11-m))*1e-4
if __name__=='__main__':
 for h in [1e-3,1e-4,1e-5,1e-6]:g(h,N=40)
 for lp in [2e-12,5e-13,1e-13]:
  for phi in [.03,.1,.3,1.]:
   x=opt(lp,phi)
   if x:
    for h in [.10,.20,.30]:major(x,h)

