"""Zero momentum on the 1.55 w cylinder. Expanded cutoffs for isolate.tex."""
from verify_plane import getHV,labels,need,polys,coeffs,norm,block_diag,np,eigh
from flint import arb,ctx
ctx.prec=160
# plane.gram with the larger tail row sum allowance for N=30.
def gram(N,p,a,Q,c,M=65536):
    l,r,_=labels(N,p,a,Q)
    l=l.astype(int);r=r.astype(int)
    P,t=polys(a,Q)
    n=len(l)
    out=np.zeros((n,n))
    tail=np.zeros_like(out)
    for odd in range(2-a):
        d=len(P)
        skip=2-a
        j=np.arange((N-p)//skip+1,M)
        D=p+skip*j+(1-a)*.125
        f=coeffs(a,odd,1,M+2*Q)
        idx=j[:,None]-np.arange(d)[None,:]
        idx2=idx+p*(1+a)
        F=(np.where(idx2<0,0,f[idx2]).T/(.93*D-c))@np.where(idx<0,0,f[idx])
        W=(F@P.reshape(d,-1)).reshape(P.shape)
        x,y=np.triu_indices(n)
        if not a:
            k=t[r]
            m=(k[x]+k[y])%2==odd
            x,y=x[m],y[m]
        out[x,y]=out[y,x]=np.einsum('ij,ij->j',P[:,l[x],l[y]],W[:,r[x],r[y]])
        B=abs(P).sum(0)
        tail[x,y]=tail[y,x]=B[l[x],l[y]]*B[r[x],r[y]]
        need(np.max(abs(F)) < .50 and tail.sum(0).max()<900 and .93*D[0]-c>3)
    return out


def certify(H):
    n=len(H)
    need(n==4076 and norm(H-H.T)<1e-8)
    e,U=eigh(H,driver='evd',check_finite=True)
    need(np.max(abs(e))<80 and min(e[1:]-e[:-1])>=0)
    need(norm(U.T@U-np.eye(n))<2.e-10)
    need(norm(H-(U*e)@U.T)<2.e-8)
    return e
def main():
    P=arb('1.55')
    g=9*P**(arb(15)/8)
    v=float(g)
    need(abs(arb(v)-g)<arb('1e-14') and 20<g<21)
    C=arb('11.045')*P**2*arb('.07')**(-arb(1)/15)
    lo=arb('11.033')*P**2-arb(1)/24
    hi=arb('11.045')*P**2-arb(1)/24+arb('1e-12')
    H,V=getHV(30,0,30,v)
    e=certify(H)
    print('P, g, C:',P,g,C,flush=True)
    for i,bd in [(1,'5.376'),(2,'8.693')]:
        y=(arb(float(e[i]))+arb('.00001')+hi)/P
        print('Ritz upper',i,y,flush=True)
        need(y<arb(bd))
    for i,c,bd in [(1,13.43,'5.29'),(2,18.46,'8.54'),(3,21.46,'10.475')]:
        S=v*v*block_diag(*[gram(30,0,a,30,c) for a in [0,1]])
        y=(arb(float(certify(H-S)[i]))-arb('.0008')+lo)/P
        cap=(arb(c)-C+lo)/P
        print('Schur lower',i,c,y,'cap',cap,flush=True)
        need(cap>arb(bd) and y>arb(bd))
    print('All N=30 comparisons passed.',flush=True)
if __name__=='__main__':main()
