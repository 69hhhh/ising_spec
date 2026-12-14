import numpy as np
from scipy.optimize import differential_evolution as opt
from scipy.special import spence
p=np.pi/2
def N(x,h):
 z=np.exp(-abs(x)*p/h)
 # int E= |x|+2h/p² Im Li2(i z)
 return abs(x)+2*h/p**2*spence(1-1j*z).imag
def tests(u,v):
 l=(u**2+1-v**2)/2
 c=np.sqrt(u**2-l*l)
 rho=abs(.5-l)
 def ratio(x,detail=False):
  t,h=x
  a=np.hypot(t+.5,h);b=np.hypot(t-.5,h)
  def U(d,a,b):
   y=(a*a-b*b)/(2*d)
   s=h/d
   return d+N(y+.5*d,s)+N(y-.5*d,s)
  w=[U(1,a,b),U(a,b,1),U(b,1,a),2*max(a,b,1)]
  q=np.hypot(c+h,rho+t)
  if detail:return x,w,q
  return -q/max(w)
 r=opt(ratio,[(0,2),(.0001,2)],tol=1e-8)
 print(u,v,-r.fun,ratio(r.x,True))
if __name__=='__main__':
 for v in [1.65,1.7,1.75,1.8,1.85,1.9,1.95,1.99,2]:tests(1.622,v)
