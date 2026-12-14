"""Finite certificates for the continuum cylinder. See proof for deterministic error allowances.
Run with OPENBLAS_NUM_THREADS=2 for speed. No external numerical input.
"""
from plane import *
def norm(X):return np.max(np.sum(abs(X),axis=1))
def diag(A):
    need(len(A)<=1200 and norm(A-A.T)<1e-9)
    e,U=eigh(A,driver='evd',check_finite=True)
    need(np.max(abs(e))<50 and min(e[1:]-e[:-1])>=0)
    need(norm(U.T@U-np.eye(len(e)))<5.e-11)
    need(norm(A-(U*e)@U.T)<2.e-9)
    return e,U
def maxeig(A):
    return diag((A+A.T)*.5)[0][-1]+1e-6
def main():
    H,V=getHV(24,0,24,9)
    e,U=diag(H); v=U.T@V@U-1.30*np.eye(len(H))
    need(-10.99219<e[0]<-10.99211 and -5.6549<e[1]<-5.6541 and -2.3549<e[2]<-2.3541 and e[3]>-.399)
    need(abs(v[0,1])>.1442 and abs(v[0,2])>.05960 and maxeig(-V)<1.49 and maxeig(V)<1.49)
    # E_0 > -11.1 by initial coercivity .93D-18.
    initial=diag(H-schur(24,0,24,6.9))[0][0]
    need(initial>-11.09)
    print('Initial Schur bound',initial, 'Ritz',e[:4],abs(v[0,1:3]))
    for i,c in enumerate([2.6,7.9,11.2]):
        S=schur(24,0,24,c)+.0005*np.eye(len(e))
        R=U.T@S@U
        T=e-e[i];T[i]=1;X=1/T;X[i]=0
        P=np.sqrt(abs(X))
        k=maxeig((R*P).T*P)
        m=sqrt(maxeig((R*X).T*X))
        J=[1,2] if i==0 else [0]
        L=v[:,J]*X[:,None]
        linv=np.linalg.norm(L,axis=0).max()
        for l,j in enumerate(J): L[j,l]+=1./9
        lin=sqrt(np.diag(L.T@R@L).max())
        print('residual',i,'S_ii, k, m, Gv, linear',R[i,i],k,m,linv,lin,flush=True)
        need(maxeig(R)<1.96 and R[i,i]<[.0094,.01295,.0185][i])
        need(k<[.044,.069,.097][i] and m<[.044,.069,.097][i])
        need(linv<[.08,.023,.051][i] and lin<[.0119,.01395,.0147][i])
    bounds=[[5.315,8.61,10.54],[5.40,8.65],[5.67,8.82],[6.09,9.10],[6.63,9.47],[7.27,9.93],[7.98],[8.75],[9.57]]
    dim=0
    for p in range(16):
        N=24 if p==0 else 20 if p<=12 else 18
        Q=24 if p<=4 else 32 if p<=14 else 34
        H,V=getHV(N,p,Q,9)
        S=schur(N,p,Q,13.1 if p==0 else 12.5)
        ev=diag(H-S)[0]-.0005
        if p==0: need(ev[0]>-11.008)
        gaps=ev[int(p==0):]+10.992
        targets=bounds[p] if p<len(bounds) else []
        need(all(t>x for t,x in zip(gaps,targets)))
        need(gaps[len(targets)]>9.99)
        if p==0:need(gaps[3]>10.54)
        print('p',p,'dim',len(H),'bounds',gaps[:len(targets)+1],flush=True)
        dim+=(1 if p==0 else 2)*len(H)
    print('Verified finite comparisons. Total dimension',dim)
    need(dim==11554)
if __name__=='__main__':main()

