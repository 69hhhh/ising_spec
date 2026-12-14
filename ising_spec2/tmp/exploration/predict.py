import math as m
from scipy.integrate import quad
from scipy.optimize import brentq
import numpy as np
g=m.pi/30;u=2*m.cos(6*g)
q=np.array([24,18,14,8])
s=lambda k:m.sin(g*k)
r=lambda k,h:(s(k)+s(h))/(s(k)-s(h))
t=np.array([1+u*u+2*u*m.cos(g*k) for k in q])
gamma=np.array([m.sqrt(2*m.tan(g*k)*m.prod(r(k,h) for h in q if h!=k)) for k in q])
A=5.332
print('t,gamma',t,gamma)
def val(x):
    y=(1+u*u-x)/(2*u)
    if y>=1:
        b=m.acosh(y)/m.pi
        f=lambda t: m.sin(t*b/2)**2
    else:
        b=m.acos(y)/m.pi
        f=lambda t:-m.sinh(t*b/2)**2
    def h(t):return 2*m.fsum(m.cosh((alpha/30-.5)*t) for alpha in q)*f(t)/(t*m.cosh(t/2)*m.sinh(t))
    return m.exp(quad(h,0,120)[0])
fa=m.sqrt(2*m.pi*A*.0209)
fb=m.sqrt(2*m.pi*A*u*.00364)
a,b=-2*m.sqrt(u)*fa*s(24)*gamma[0]/(2*m.pi*A),2*m.sqrt(u)*fb*s(18)*gamma[1]/(2*m.pi*A)
M=np.array([[x*val(x)/np.prod(x-np.delete(t,i))*x**k for k in [0,1]] for i,x in enumerate(t)])
v=np.linalg.solve(M[:2],[a,b])
print('fa,b',fa,fb,'res',M@v,'v',v)
def l(x):return x*val(x)*v.dot([1,x])/np.prod(x-t)
print('L',l((u-1)**2))
for z in [-.05,-.1,-.15,-.2,-.25,-.3,-.35,-.4,-.45]:
    x=4*z*(1+u)**2/(1+z)**2
    print(x,l(x))
