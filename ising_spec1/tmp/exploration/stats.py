from plane import *
from math import pi
def stats():
    D=[];G=[]; caps=[]
    for p in range(16):
        N=24 if p==0 else 20 if p<=12 else 18
        Q=24 if p<=4 else 32 if p<=14 else 34
        H,V=getHV(N,p,Q,9)
        S=schur(N,p,Q,12.5)
        e=eigh(H-S,eigvals_only=True)-.001+10.992
        d=np.diag(H)
        print('p',p,len(e),e[:4].round(4),flush=True)
        j=1 if not p else 2
        G.extend(list(np.minimum(e[int(p==0):],9.99))*j)
        D.extend(list(d)*j)
    for s in [1.,1.1,1.25,1.4,pi,5.,5.2,5.4,5.6,5.8,2*pi]:
        from tcs import basis
        q=np.exp(-.93*s)
        Z=sum([len(basis(a,k))*len(basis(a,j))*np.exp(-s*(.93*((k+j)/2+(1-a)*.125)-2.508)) for a in [0,1] for k in range(81) for j in range(81-k) if (k+j)%2==0 and (k+j>40 or abs(k-j)>30 or (abs(k-j)>24 and k+j>36))])
        print(s,sum(np.exp(-s*np.array(G))),Z)
if __name__=='__main__':stats()
