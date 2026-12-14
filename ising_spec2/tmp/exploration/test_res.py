from ab_bound import *
from math import pi
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import roots_legendre
from mpmath import mp
mp.dps=100
rows=polynomials()
u=float(u);den=(1+u)**2;lam=float(lam);z0=float(z0)
Z=lambda m:(1-np.sqrt(1-m*m/den))/(1+np.sqrt(1-m*m/den))
poles=np.array([Z(m) for m in [1,u,2*np.cos(pi/30),2*u*np.cos(7*pi/30)]])
tt,w=roots_legendre(400);w/=2;tt=(tt+1)*pi/2
v=np.cos(tt/2)**2
y,e=np.array([[float(at(row,B(t))) for t in v] for row in rows])
h=675*81/8*2*pi*u/den*(1-28*v/(5.32729**2*den))/np.sqrt(1-lam*v)
L=np.log(y*h*(1-np.sqrt(e/y+1e-14))**2)
def O(z):
 return np.sqrt((1+z)/2)*np.exp(.5*np.sum(w*L*(1-z*z)/(1+z*z-2*z*np.cos(tt))))
def dist(z,q):return (z-q)/(1-z*q)
def coef(z,n=4):return (-1)**n*O(z)*np.prod(dist(z,poles[:n]))*np.sqrt(1-z*z)/z
def get(z,n=4,l0=.144):
 a=coef(z0,n)*l0
 d=abs(dist(z,z0))
 return a*np.sqrt(1-d*d)-d*np.sqrt(1-a*a)
for n in [3,4]:
 print(n,'max',1/coef(z0,n))
 for i,x in enumerate(poles[:n]):
    ox=O(x)
    c=(-1)**n*ox*np.prod(dist(x,np.delete(poles[:n],i)))/(4*den*(1-x)/(1+x)**3*x*np.sqrt(1-x*x))
    print(i,x,ox,c,get(x,n),get(x,n)/c,1/c)
 for z in [-.05,-.10,-.15,-.20,-.25,-.3,-.35,-.4,-.45]:
    print('s',round(4*den*z/(1+z)**2,4),'z',z,'negL',np.round([-get(z,n,l)/coef(z,n) for l in [.144,.16,.18,.20]],6))
 print('at zero lower derivative',get(0,n)*4**-1/den/O(0)/np.prod(poles[:n]))
