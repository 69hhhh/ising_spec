from corr import *
def root(h=.25,eps=3.81e-12):
 t=.05+np.arange(1+int((2.05-h)/.025))*.025
 n=len(t)
 a=5.33
 z=np.r_[np.arange(8.33,13,.015),np.arange(13,23,.05),np.arange(23,70,.2),np.arange(70,250,.5)]
 g=mat(t,z)*(z*(np.exp(-h*a)-np.exp(-h*z)))[:,None]
 G=np.c_[g,-g,np.full(len(z),-1.)]
 A0=mat(t,[a])*(h*np.exp(-h*a))
 L=linprog(np.r_[np.ones(2*n)*eps*(1+np.exp(-h*a))*1e6,.00322*1e6],A_ub=np.vstack((G,G*np.r_[-np.ones(2*n),1])),b_ub=np.zeros(2*len(z)),A_eq=np.c_[A0,-A0,0],b_eq=[1],options={'primal_feasibility_tolerance':1e-9})
 if L.success:
  v=L.x[:n]-L.x[n:-1];print(h,L.fun/.0179*1e-6,sum(abs(v)),L.x[-1])
  print(np.c_[t,v][abs(v)>1e-6])
if __name__=='__main__':
 for h in [.05,.15,.25,.35]:
  root(h)

