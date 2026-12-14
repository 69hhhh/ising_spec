from null_hardy import *
import numpy as np
from scipy.special import roots_legendre,beta
W=series(polynomials(),N=16384)
from pathlib import Path
Path('tmp/exploration/aares.log').write_text('\n'.join(str(q) for q in W))
poles=np.array([float(z(x*x)) for x in (1,u,2*(B.pi()/30).cos(),2*u*(7*B.pi()/30).cos())])
u=float(u);den=(1+u)**2
C=np.array([float(a) for a in W]);C[0]*=.5
def O(z):return .96*np.sqrt((1+z)/2)*np.exp(np.polynomial.polynomial.polyval(z,C))
p=poles[0]
res=4*den*(1-p)/(1+p)**3*p*np.sqrt(1-p*p)/O(p)/np.prod((poles[1:]-p)/(1-poles[1:]*p))
print('res',res)
x,w=roots_legendre(500)
x=.5*(1+x);w=w/2
y=np.sqrt(x);hh=(1+y)*(1+u*y)
q=-(1-y)*(1-u*y)/hh
K=135*np.sqrt(u)/(8*5.33)*(1-x)**2/(hh**2*np.sqrt(1-q*q)*O(q)*np.prod((poles[:,None]-q)/(1-poles[:,None]*q),0))
e=(q-p)/(1-q*p)
def integr(a,b):
 k=x**a*(1-x)**b*w/beta(a+1,b+1)*K
 return np.array([k@(e**n*np.sqrt(1-e*e)) for n in range(9)])
a,b=integr(24,18),integr(5,35)
print(a,b)
t=a[1]/b[1]
print('coef',t,a-t*b)
L=(.62086-t*.29752-np.linalg.norm((a-t*b)[1:]))/(a[0]-t*b[0])*res
print('reslower',L,'gam',L*2*np.pi*5.33/(2*np.sqrt(u)*.86*np.sin(6*np.pi/30)))

