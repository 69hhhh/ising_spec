"""Two-sided Schur comparisons for the higher part of the second virial count.
Use the common plane input and the chiral polynomial tables of virial_levels.py.
"""
from virial_levels import polys, coeffs, labels, getHV, need, np, block_diag, root
from scipy.linalg import eigh
from math import floor,ceil
def rowsum(A):
    return abs(A).sum(axis=1).max()
def eig(A):
    n=len(A)
    need(n<=2800 and rowsum(A-A.T)<1.e-9)
    e,U=eigh(A,driver="evd",check_finite=True)
    need(np.max(abs(e))<55 and np.all(np.diff(e)>=0.))
    need(rowsum(U.T@U-np.eye(n))<1.e-10)
    need(rowsum(A-(U*e)@U.T)<5.e-9)
    return e
def gram8(N,p,a,Q,c,M=65536):
    l,r,_=labels(N,p,a,Q)
    l=l.astype(int);r=r.astype(int)
    P,t=polys(a,Q)
    n=len(l)
    need(n<=1450)
    out=np.zeros((n,n))
    tail=np.zeros_like(out)
    for odd in range(2-a):
        d=len(P)
        step=2-a
        j=np.arange((N-p)//step+1,M)
        D=p+step*j+(1-a)*.125
        den=(.93 if c>0 else 1.07)*D-c
        need(den[0]>3)
        f=coeffs(a,odd,1,M+2*Q)
        idx=j[:,None]-np.arange(d)[None,:]
        idx2=idx+p*(1+a)
        F=(np.where(idx2<0,0,f[idx2]).T/den)@np.where(idx<0,0,f[idx])
        need(np.max(abs(F))<.50)
        W=(F@P.reshape(d,-1)).reshape(P.shape)
        x,y=np.triu_indices(n)
        if not a:
            k=t[r]
            sel=(k[x]+k[y])%2==odd
            x,y=x[sel],y[sel]
        B=abs(P).sum(0)
        tail[x,y]=tail[y,x]=B[l[x],l[y]]*B[r[x],r[y]]
        for i in range(0,len(x),24000):
            s=x[i:i+24000];u=y[i:i+24000]
            out[s,u]=out[u,s]=np.einsum('ij,ij->j',P[:,l[s],l[u]],W[:,r[s],r[u]])
    need(rowsum(tail)<1000)
    return out
def run():
    data=[]
    for p in range(21):
        N=28 if p<=10 else 26 if p<=14 else 42-p
        Q=28 if p==0 else 34 if p<=6 else 38 if p<=10 else 42
        H,V=getHV(N,p,Q,9)
        upper=eig(H)+.000001
        lower=.93*np.sort(np.diag(H))-13.500001
        cut=floor(10*(.93*(N+1)-3.05))/10
        L=([2.6] if p==0 else [])+([8.1,11.35] if p<=6 else [])+([14.1,16.9] if p<=14 else [])+[cut]
        for c in L:
            need(c<.93*(N+1)-3.01)
            S=81*block_diag(*[gram8(N,p,a,Q,c) for a in [0,1]])
            lower=np.maximum(lower,np.minimum(eig(H-S)-.00013,c-13.500001))
        for c in ([-24.502] if p==0 else [])+([-19.3] if p<=10 else [])+[-14.3,-11.6]:
            S=81*block_diag(*[gram8(N,p,a,Q,c) for a in [0,1]])
            use=(lower>=c+13.50001)&(upper<cut-13.50001)
            upper=np.where(use,np.minimum(upper,eig(H-S)+.00013),upper)
        need(np.all(lower<upper))
        if p==0:
            vl=floor(1.e6*lower[0])-1;vu=ceil(1.e6*upper[0])+1
            print("vacuum",vl,vu,flush=True)
            need(-11001120<vl<vu<-10995040)
        for k in range(int(p==0),len(H)):
            l=floor(1.e6*lower[k])-1-vu;u=ceil(1.e6*upper[k])+1-vl
            data.append((p,k,l,u))
        print("p",p,"dim",len(H),"first gap",data[-len(H)+int(p==0)],flush=True)
        np.savetxt(root/"data/vir8_levels.txt",sorted(data,key=lambda row:row[2]),fmt="%d")
    print("total",sum(1+int(p>0) for p,_,_,_ in data))
if __name__=="__main__":
    run()

