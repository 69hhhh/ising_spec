from design_cyl import *
import numpy as np
from numpy.polynomial.polynomial import polymul
from numpy.polynomial.chebyshev import chebval,cheb2poly
q=8;a,A,b,B,c=conf(q)
def testb(n,h,d,tt=.12):
 x=(a+A)/2;y=(b+B)/2
 z=lambda e: 2*exp(h*(c-e))-1
 r=lambda e: exp(-acosh(z(e)))
 P=np.array([1])
 for j in range(d):
    t0=r(x+(A-a)/2*cos(pi*(2*j+1)/(2*d)))
    P=polymul(P,[-t0]+[(1-t0**2)*t0**(i-1) for i in range(1,n+1)])[:n+1]
 U=chebval(z(y),P[::-1])
 Y=abs(chebval(-1-2*exp(h*c),P[::-1])/U)*exp(tt*y)
 vals=[exp(tt*(y-E))*chebval(z(E),P[::-1])/U for E in (a,A,b,B)]
 return vals+[2*4.6*exp(tt*(y-c))/U,log(Y),tt+n*h]
if __name__=='__main__':
 for d in [3,4,5]:
    for h in [.11,.13,.14,.15,.16,.18,.2,.23]:
      n=next(n for n in range(22,45) if testb(n,h,d)[5]>86)-1
      print(d,n,h,np.round(testb(n,h,d),9))

