import numpy as np
from scipy.special import comb
from stepgate2 import gate
p,k,l,u=np.loadtxt('data/virial_levels.txt').T
g=2.-(p==0)
def U(P,r,a,t=1.25,d=.3):
    E=(l+u)/2e4
    E[l>=150000]=l[l>=150000]/1e4
    R=sum([grp*np.exp(-np.array([t+j*d for j in range(r+1)])*(en-5.25)) for en,grp in zip(E,g)])
    T=t+np.arange(r+1)*d
    w=(np.expm1(P*np.log1p(R*np.exp(-5.25*T)))*np.exp(5.25*T))**2/(2*P)
    f=comb(r,np.arange(r+1))*(-np.exp((a-10.5)*d))**np.arange(r+1)
    return f@w
def gates():
    H1,v,L,N=gate(64,14,8,.12,14.22,1,8)
    H2,v2,L2,N2=gate(204,12,6,.12,14.19,1,8)
    print(L,L2,N,N2,flush=True)
    return H1,H2
if __name__=='__main__':
    H1,H2=gates()
    t=np.arange(12.,14.9,.1)
    print(np.round(np.array([t,H1(t),H2(t)]).T,7))
    for P in (16,64):
        for d in (.3,.15,.6):
            print(P,d,[round(U(P,r,10.458,1.25,d),6) for r in (0,2,4,6,8)])

