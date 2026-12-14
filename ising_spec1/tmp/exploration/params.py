import numpy as np
from math import exp
def test(t,u,thresh=10.5,ep=7e-11,v1=.135,v2=.05):
    a=5.315;b=5.36;c=8.61;d=8.66
    T=.00493-v1**2/b-v2**2/d
    s=exp(-u*thresh)
    A=v1**2*exp(-b*t)*(exp(-b*u)-s)
    B=v2**2*exp(-d*t)*(exp(-d*u)-s)
    p=exp(-u*a);q=exp(-u*c)
    gap=exp(-u*b)-q
    L=np.arange(10.54,40,.002);x=np.exp(-u*L);r=(s-x)*np.exp(-t*L)*L
    # diagonalize in evaluation coordinates (P(x1),P(x2)) 
    alpha=T*max(r*(q-x)**2)/gap**2;beta=T*max(r*(p-x)**2)/gap**2
    e=ep*(1+s)/gap**2
    return (alpha+e*(1+q)**2)/A+(beta+e*(1+p)**2)/B, A,B,beta,e*(1+p)**2
for v1,v2 in [(.135,.05),(.137,.051),(.138,.052),(.14,.053)]:
 for ep in [6e-11,1e-10,2e-10]:
    print(v1,v2,ep,min((test(t,u,10.5,ep,v1,v2)[0],t,u) for t in np.arange(.65,1.21,.03) for u in np.arange(.1,.24,.02)))
print(test(.88,.16))
