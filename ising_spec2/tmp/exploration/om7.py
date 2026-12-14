from best7 import *
import err7
def get(j,h0,a0,P7,its=330):
    b=r[j];t=(1+b)**2;t1=t+2*b*(np.cosh(h0)-1)
    sa=t1/co**2
    X0=(1+(1-b*b)/sa+np.outer([1,-1],np.sqrt((1-t/sa)*(1-(1-b)**2/sa))))/2
    X0=X0.flatten()
    deg=max(sum(w) for w in W)
    AtX=np.array([math.comb(deg,q)*X0**q*(1-X0)**(deg-q) for q in range(deg+1)])
    mat=dataGen(1,j,W)
    Z7=(cv(P7*mp.diag(a0)*mat)@AtX).reshape(len(W),2,N)
    Z=(cv(P*mp.diag(a0[:n,:])*mat[:n,:])@AtX).reshape(n,2,N)
    Z=np.concatenate([Z,Z7/np.sqrt(m*m*sa-28)]).reshape(n+len(W),-1)
    U=np.eye(len(Z))/len(Z)
    y=np.sum(Z**2,axis=0).reshape(2,-1).mean(axis=0)/len(Z)
    for it in range(its):
        H=(Z*np.tile(w/k/y/2,2))@Z.T
        e,u=np.linalg.eigh(H[:n,:n]);q,l=np.linalg.eigh(H[n:,n:])
        if e[-1]>q[-1]:u0=np.r_[u[:,-1],np.zeros(len(W))]
        else:u0=np.r_[np.zeros(n),l[:,-1]]
        val=((u0@Z)**2).reshape(2,-1).mean(0)
        y=((it+1)*y+2*val)/(it+3);U=((it+1)*U+2*np.outer(u0,u0))/(it+3)
    print(j,b,h0,np.exp((w/k)@np.log(y)/2),flush=True)
    return err7.extract(None,U)
if __name__=='__main__':
 _,d0,P7=prep(0)
 err7.P7=P7
 print('diff',mp.norm(P-err7.L))
 rows={j:get(j,2.6,d0,P7) for j in (1,2,3,5)}
 Path("tmp/exploration/w7.json").write_text(json.dumps(rows))

