import numpy as np
from scipy.special import betainc
from shell_bounds import W
def f(E):return np.exp(1.25*(8.65-E))*np.polynomial.polynomial.polyval(np.exp(.15*(8.65-E)),list(map(float,W)))
def J(E,n,u,beta=.15,k=2):
 v=np.ones(n)/n
 w=v
 for i in range(2*k-1):w=np.convolve(w,v)
 w=w[len(w)//2:]
 th=np.arccos(2*np.exp(-beta*(u-5.03))-1);s=np.arange(1,len(w))
 c=np.r_[th/np.pi,2/np.pi*np.sin(th*s)/s*w[1:]/w[0]]
 return np.polynomial.chebyshev.chebval(2*np.exp(-beta*(E-5.03))-1,c)
def h(E,P):return betainc(3*P,3*P+1,np.exp(-.141*(E-5.03)))
p=np.arange(.001,9,.002);ms=[5.34,8.33,8.45,8.645,8.70,8.8,8.9,9,9.10];E=np.hypot(p[None,:],np.array(ms)[:,None])
B=np.prod([h(E,2**j) for j in range(6,15)],axis=0)
for n,k in [(28,2),(19,3),(55,1),(14,4)]:
 for tau in [9.4,9.55,9.7,9.8]:
  G=J(E,n,tau,k=k)*J(E,n+4,9.8,k=k)
  a=J(E,n,tau,k=k)
  v=J(np.array([10.06,11.,13.]),n,tau,k=k)
  z=J(np.array([10.06,11.,13.]),n+4,9.8,k=k)
  val=.004*(f(E)*B*G).sum(1)
  r=10.2171+.0037+.0409+.0466*v[0]+.3*v[0]*z[0]
  print(n,tau,round(r,5),np.round(v,4),np.round(val,4),np.round(r-(val[0]+val[3]),4))

