from bghp2 import *
def see(ll,la,full,verbose=1):
 lp=([ll]*4 if type(ll)!=list else ll)+[3.];M=mats(la,lp)
 R=[.23,.09,.07,.06,.55] if full else [.25,.39,.36]
 L=[fast(k,l,tuple(v))[0] for (k,v),l in zip(getc(a(0)).items(),lp)]
 ix=[5,8,7,5,6] if full else [5,5,5]
 cols=13 if full else 7
 A=stack([mat([x[:cols] for x in p.tolist()[:n]])*a(t).sqrt() for p,n,t in zip(M,ix,R)])
 B0=mat(sum(ix),sum(ix));T=0
 for n,z in zip(ix,L):
    for j in range(n):
        for k in range(n):B0[T+j,T+k]=z[j,k]
    T+=n
 W=pinv(A);Z=W*B0
 D0=B0.inv()*A
 J=np.abs(cv(Z));H=np.abs(cv(D0));e=J@H
 s=J[0]*np.linalg.norm(cv(D0*W),axis=1)
 err=J@np.abs(cv(D0*W))
 print(ll,la,full,round(1/np.linalg.norm(cv(W)[0]),3),'rel',np.max(np.sum(err,axis=1)),'err',s.sum(),flush=True)
 if verbose:
    print('sens',np.round(np.log10(np.maximum(s,1.e-12)),1))
    for n in (1,5,7,9):
        acc=[]
        for ij,h,size in zip(getc(la),lp,ix):
            i,j=divmod(ij,10)
            k=2*np.pi*np.sinh(n*h)*float(abs(mass(i,n)*mass(j,n)))*la*(la/6.9282)**(n-1)
            acc+=[k]*size
        print(n,s@acc)
 return W,Z,D0
if __name__=='__main__':
 for l,t,k in [(4.3,.006,1),(4,.01,1),(4,.01,0),(3.7,.018,0),(3.5,.024,0),(3.3,.04,0)]:
    see(l,t,k)
