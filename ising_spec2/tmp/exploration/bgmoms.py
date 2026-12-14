import numpy as np
from math import comb
p,k,l,u=np.loadtxt("data/vir8_levels.txt").T
def trace(t,P,po=2):
    H=np.exp(-np.outer(t,(l+u)/2e6))@(2.-(p==0))
    T=np.expm1(P*np.log1p(H))
    return (T**2+.5*T**4)/(2*P)*np.exp(10.458*t)
def moment(t,P,n,dt=.2,e=20):
    s=t+np.arange(n+1)*dt;w=np.array([(-1.)**i*comb(n,i) for i in range(n+1)])
    T=trace(s,P)
    v=w@T
    return v*np.exp((e-10.458)*t)/(1-np.exp(-dt*(e-10.458)))**n,np.sum(abs(w)*T)/v
if __name__=='__main__':
 for P,t0,e in [(16,1.03,21),(64,1.54,20),(2048,1.865,20.18),(8,.89,21)]:
    print('P',P)
    for n in range(0,13,2):
        ops=[(u,a,t,d) for t in np.linspace(t0,t0+.7 if P<2000 else t0+.12,5) for d in [.06,.1,.13,.2,.28] for u,a in [moment(t,P,n,d,e)] if 0<a<1.e9]
        print(n, min(ops,default=None))
