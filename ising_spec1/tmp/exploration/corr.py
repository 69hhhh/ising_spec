from filters3 import *
def go(p=5e-7,cut=10.63):
 v=best(1,p,cut,.025,1.8,.05)
 print('init',v[:2])
 return v[2]
def mat(t,z):return np.exp(-np.outer(np.atleast_1d(z),t))
def ev(q,z):return mat(q[:,0],z)@q[:,1]
def improve(q,tail0=10.25,step=.11,N=25,mc=1e8,sl=.01,minE=8.33,detail=False):
 t=.05+step*np.arange(N);n=len(t)
 z=np.r_[np.arange(minE,13,.02),np.arange(13,23,.05),np.arange(23,65,.25),np.arange(65,160,1.),np.arange(160,450,6.),tail0]
 w=np.sqrt(z*(.18+z/9))
 # optimize r2: r2 small everywhere; qs-r2 small on tail; r2(A)=0
 a=mat(t,z)*w[:,None]
 y=ev(q,z)*w
 k=(z>=tail0)
 g=np.r_[a,-a,a[k],-a[k]]
 C=np.column_stack((g,-g,np.r_[-np.ones(2*len(z)),np.zeros(2*sum(k))]))
 G=mat(t,5.335)
 L=linprog(np.r_[np.ones(2*n)*1e-14,1],A_ub=np.vstack((C,np.r_[np.ones(2*n),0])),b_ub=np.r_[np.zeros(2*len(z)),y[k]+sl,-y[k]+sl,mc],A_eq=np.c_[G,-G,0],b_eq=[0],options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-10,'small_matrix_value':1e-12})
 if L.success:
  v=L.x[:n]-L.x[n:2*n]
  r=np.c_[t,v][abs(v)>1e-8]
  if detail:print(r)
  return L.x[-1],sum(abs(v)), np.max(abs(y[k]-ev(r,z[k])*w[k])),r
if __name__=='__main__':
 import warnings
 warnings.filterwarnings('ignore')
 q=go(2.6e-7,10.64)
 for t in [10.25,10.45,10.58,10.64]:
  for step in [.12,.18,.25,.32]:
   for sl in [.003,.01,.025]:
    L=improve(q,t,step,int(2.8/step),2e8,sl)
    if L:print(t,step,sl,*np.round(L[:3],5))

