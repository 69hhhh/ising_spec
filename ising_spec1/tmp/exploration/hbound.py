import numpy as np
from fractions import Fraction
from scipy.optimize import minimize
from pathlib import Path
from math import *
moms=list(map(Fraction,Path('tmp/exploration/chmom7.txt').read_text().splitlines()))
pA=.72478146;pB=-.01542786
z=lambda x:(1-np.sqrt(1-x))/(1+np.sqrt(1-x))
def prepare(u):
 d=np.arange(.5,10000)/10000*pi
 j=(1-u)/(1+u)
 s=(1+u)**2/np.cos(d/2)**2
 p=1/2+(1-u**2)/(2*s)
 q=np.sqrt(1-(1-u)**2/s)*np.sin(d/2)/2
 t=np.r_[p+q,p-q]
 f=pA*t**7+(pB if u>1.01 else pA)*(1-t)**7
 return f
def fit(u=1,deg=4,pa=.92989,pb=.0207,show=0):
 f=prepare(u)
 M=np.array([[float(moms[i+j]-Fraction(pa)*Fraction(pA)**(i+j)-Fraction(pb)*Fraction(pB)**(i+j)) for i in range(deg+1)] for j in range(deg+1)])
 B=np.linalg.inv(np.linalg.cholesky(M).T)
 X=np.polynomial.polynomial.polyvander(f,deg)@B
 def g(t):
  return np.mean(2*np.log(abs(X@t)))-np.log(t@t)
 x=np.linalg.eigh(X.T@X)[1][:,-1]
 best=(-100,[])
 for i in range(6):
  res=minimize(lambda t:-g(t),x if i==0 else np.random.randn(len(x)),method='BFGS')
  if -res.fun>best[0]:best=(-res.fun,res.x)
 v=B@best[1]/np.linalg.norm(best[1])
 print('max x weight',exp(best[0]),'coeff',v,'c_right',.5*exp(-best[0]))
 if show:print('f x^2',np.quantile((np.polynomial.polynomial.polyval(f,v))**2,[0,.1,.25,.5,.8,.9,1]))
if __name__=='__main__':
 for u in [1,(1+sqrt(5))/2]:
  for i in [2,3,4]:fit(u,i,show=1)
 for i in [1,1.618,1.71,1.989]:print(i,z(i*i/4),z(i*i/4)**2*3*pi/32)

