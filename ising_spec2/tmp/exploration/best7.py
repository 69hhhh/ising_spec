from highopt import *
from err7 import makeCov
import sev5
import E8s
def unit(j,k):
 u=mp.cos(k*mp.pi/30)*2;b=mp.cos(k*mp.pi/5)*2
 q=[0,1,b,u,b*2*mp.cos(k*7*mp.pi/30),b*2*mp.cos(k*4*mp.pi/30)]
 return (q[j] if j<6 else b*q[j-3])
def ra(i,k):return unit(i,k)/unit(i,1)**k
def dataGen(i,j,W):
   deg=max(sum(w) for w in W)
   mat=mp.matrix(len(W),deg+1)
   atom=[{k0:ra(j0,k0) for k0 in slist} for j0 in [i,j]]
   for idx,l in enumerate(W):
      for q in range(1<<len(l)):
        k0=sum(s for h,s in enumerate(l) if q>>h&1)
        r0=mp.fprod(atom[1-(q>>h&1)][t] for h,t in enumerate(l))
        for h0 in range(deg+1-sum(l)):
            mat[idx,k0+h0]+=r0*math.comb(deg-sum(l),h0)/math.comb(deg,k0+h0)
   return mat
def ca(i,j,W,a0,P7):
   cc=copy.copy(ab)
   ri,rj=r[i],r[j]
   t=(ri+rj)**2;s0=(ri-rj)**2
   cc.t=t;sa=cc.S=t/co**2
   X0=(1+(ri**2-rj**2)/sa +np.outer([1,-1],np.sqrt((1-t/sa)*(1-s0/sa))))/2
   X0=X0.flatten()
   deg=max(sum(w) for w in W)
   AtX=np.array([math.comb(deg,q)*X0**q*(1-X0)**(deg-q) for q in range(deg+1)])
   mat=dataGen(i,j,W)
   Z7=(cv(P7*mp.diag(a0)*mat)@AtX).reshape(len(W),2,N)
   Z=(cv(P*mp.diag(a0[:n,:])*mat[:n,:])@AtX).reshape(n,2,N)
   cc.Z=np.concatenate([Z,Z7/np.sqrt(m*m*sa-28)])
   cc.h=cn*2*np.pi*ri*rj/t*(1-28/(m*m*sa))/np.sqrt(1-s0/sa)/(2 if i==j else 1)
   return cc
def res(i,j,k):
   a=(r[k]**2-r[i]**2-r[j]**2)/2/r[i]/r[j]
   h=round(np.arccos(a)/j0)
   R=E8s.rat(i,j,h)
   return F[k]*np.sqrt(abs(R)*r[i]*r[j])*np.sin(j0*h)/(np.pi*m)
def opt(i,j,k,W,a0,P7,steps=80):
   cc=ca(i,j,W,a0,P7)
   x=z(r[k]**2/cc.t)
   cc.p=np.array([x])
   cc.H=np.array([[1/(1-x*x)]])
   cc.pi=(1-cc.p[:,None]**2)/(1+cc.p[:,None]**2-2*cc.p[:,None]*np.cos(v))*(w/probe.k)
   y=res(i,j,k)
   cc.b=np.array([np.sqrt((1+x)/2)*y/(4*cc.t*(1-x)/(1+x)**3*(1-x*x)*x)])
   print(i,j,'->',k,x,y,flush=True)
   Q=eval5([cc],steps)
def prep(nlev):
 if nlev==0:return W,makeCov(W,G7)[0],mp.cholesky(G7)**-1
 W0,g=dataread(nlev)
 sev5.W=W0
 return (W0,*calc(W0,g))
if __name__=='__main__':
 d=prep(int(sys.argv[1]))
 for i,j,k0 in [(1,4,6),(1,5,7),(1,6,7),(2,4,7),(3,3,7),(1,7,8),(2,6,8),(4,4,8),(3,5,8)]:opt(i,j,k0,*d)

