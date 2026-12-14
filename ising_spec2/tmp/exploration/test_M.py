from lower_lp import *
import sys
def opt(q,h=.18,n=2,dt=.025,kappa=1.e-12,p=2,start=.04,pen=8,j=3.5,tmax=4.4):
 lo=PA;hi=QA
 A,B=np.hypot([5.332,8.627],q)
 t=np.arange(.05,tmax+.001,dt)
 y=np.hypot(z,q)
 Wm=W(y,2*p)*np.sqrt(z/y)
 Q=1+pen*((10.475-z).clip(0)/1.365)**j
 # natural first-derivative suppressed at A
 C=pol(t,y,B)*Wm[:,None]
 u=np.exp(t*B)*kappa
 mask=u<1e2
 t=t[mask];C=C[:,mask]
 u=u[mask]
 s=pol(t,[B,A],B)
 mat=np.r_[C,-C]
 J=np.tile(Q,2)
 v,d,res=lp(np.r_[u,1,0],np.c_[mat,-J,J*0],J*0,s,[1,0])
 return t,v
def test(q,t,u,h=.2,p=2,step=.05,tmax=4.65,ee=2.3e-19):
 A,B=np.hypot([5.332,8.627],q)
 y=np.hypot(z,q)
 Wm=W(y,2*p)*z/y
 V=pol(t,y,B)@u
 # M shifted at roots A,dA,B,dB
 s=np.arange(.05,tmax-4*h+.001,step)
 c=np.r_[ee*np.exp(9.11*s)*(1+np.exp(h*QA))**2*(1+np.exp(h*QB))*(1+np.exp(h*8.693)),.00060,.00114]
 mm=[];bb=[]
 for r in [[PA,PA,PB,8.54],[QA,QA,QB,8.693]]:
    mm.extend([np.c_[-Z(s,z,h,0,r,9.11),np.tile([-1,0],(len(z),1))],np.c_[Z(s,E,h,0,r,9.11),np.tile([0,-1],(len(E),1))]])
    bb.extend([-(Wm*V)**2,np.zeros(len(E))])
 v,d,f=robust(np.vstack(mm),np.concatenate(bb),c,mul=1e7)
 return f,s,v
def trial(q,kappa,pen,j=3.5,p=2):
 t,u=opt(q,kappa=kappa,pen=pen,j=j,p=p,dt=.05)
 f,s,v=test(q,t,u,p=p)
 A,B=np.hypot([5.332,8.627],q)
 size=np.exp(B*t)@abs(u)
 vv=abs(pol(t,np.hypot(E,q),B)@u)
 print(q,kappa,pen,j,'err %.3g M %.3g size %.3g z %.3g D %.3g'%(max(vv),f,size,abs(pol(t,np.hypot([9.11],q),B)@u)[0],abs(pol(t,[A],B)@(t*u))[0]),flush=True)
 return f,t,u,s,v
if __name__=='__main__':
 for q in [float(sys.argv[1])]:
    for kappa in [5.e-13,5.e-15,5.e-17,5.e-19,5.e-21]:
      for pen in [3,30,300,3000]:
       try:trial(q,kappa,pen)
       except (RuntimeError,ValueError):pass

