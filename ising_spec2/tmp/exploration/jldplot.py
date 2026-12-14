from revplot import *
import numpy as np
from scipy.optimize import differential_evolution as de
def f(x,h,i=I,j=4.418,b=B,g=G):
 def obj(ay):
    a,y=ay
    q=i*sinh(y)
    u=i*cosh(y)
    v=hypot(j,q+b*sinh(a))-b*cosh(a)
    L=(u-v)/2
    if L>i or b*cosh(a)-L>j:return 100+b*cosh(a)+abs(L)
    return g*g-i*i+2*L*(u-q*tanh(x-a)+g*cos(h*pi/30)/cosh(x-a))
 r=de(obj,[(-3,3),(-4,4)],tol=1e-6)
 return round(-r.fun,4),np.round(r.x,4)
if __name__=='__main__':
 for h,x in enumerate([.87,.87,.86,.84,.81,.77,.72,.66,.59,.50,.37,.16]):
    print(h,x,f(x,h),f(x,h,2*B,4.418,G,B))


