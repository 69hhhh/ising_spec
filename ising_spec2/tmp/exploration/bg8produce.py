from best7 import *
import err7
from functools import lru_cache
@lru_cache(None)
def mats(i,j):
   mat=dataGen(i,j,W)
   return cv(P7*mp.diag(a0)*mat),cv(P*mp.diag(a0[:n,:])*mat[:n,:])
def get(ij,h0,its=130):
    i,j=divmod(ij,10)
    b=r[i]*r[j];t=(r[i]+r[j])**2;t1=t+2*b*(np.cosh(h0)-1)
    sa=t1/co**2
    X0=(1+(r[i]**2-r[j]**2)/sa+np.outer([1,-1],np.sqrt((1-t/sa)*(1-(r[i]-r[j])**2/sa))))/2
    X0=X0.flatten()
    deg=max(sum(w) for w in W)
    AtX=np.array([math.comb(deg,q)*X0**q*(1-X0)**(deg-q) for q in range(deg+1)])
    V,U=mats(i,j)
    Z=np.concatenate([(U@AtX).reshape(n,2,N),(V@AtX).reshape(len(W),2,N)/np.sqrt(m*m*sa-28)]).reshape(n+len(W),-1)
    U=np.eye(len(Z))/len(Z)
    y=np.sum(Z**2,axis=0).reshape(2,-1).mean(axis=0)/len(Z)
    for it in range(its):
        H=(Z*np.tile(w/k/y/2,2))@Z.T
        e,u=np.linalg.eigh(H[:n,:n]);q,l=np.linalg.eigh(H[n:,n:])
        if e[-1]>q[-1]:u0=np.r_[u[:,-1],np.zeros(len(W))]
        else:u0=np.r_[np.zeros(n),l[:,-1]]
        val=((u0@Z)**2).reshape(2,-1).mean(0)
        y=((it+1)*y+2*val)/(it+3);U=((it+1)*U+2*np.outer(u0,u0))/(it+3)
    print(ij,h0,np.exp((w/k)@np.log(y)/2),flush=True)
    den=cn*2*np.pi*b/t1*(1-28/(m*m*sa))/np.sqrt((1-t/sa)*(1-(r[i]-r[j])**2/sa))/(2 if i==j else 1)
    return np.log(y*den),U
if __name__=='__main__':
 _,a0,P7=prep(0)
 err7.P7=P7
 out={}
 for ij in (11,12,13,15,26):
    for j in ([3.] if ij==26 else [4.3] if ij==15 else [3.5,3.8,4.3]):
        out[str(ij)+'_'+str(j)]=err7.extract(None,get(ij,j,300)[1])
 Path("data/bg8_rows.json").write_text(json.dumps(out))
