from err7 import *
import err7
d0=makeCov(W,G7)[0]
P7=mp.cholesky(G7)**-1
err7.P7=P7
def optO(c0,j,h0,its=260):
   cc=sub(c0,j,[0,1,2],d0[:n,:])
   b=r[j];t=cc.t;t1=t+2*b*(np.cosh(h0)-1)
   sa=cc.S=t1/co**2
   ad.R4=singlevec(j)
   X0=(1+(1-r[j]**2)/sa +np.outer([1,-1],np.sqrt((1-cc.t/sa)*(1-(1-r[j])**2/sa))))/2
   cc.Z=ad.Zmake(d0[:n,:],X0)
   cc=ch2(cc,j,d0,P7)
   Z=cc.Z.reshape(len(cc.Z),-1)
   y=np.sum(Z**2,axis=0).reshape(2,-1).mean(axis=0)/len(Z)
   weights=[.05,.0,.0]
   U=np.eye(len(Z))/len(Z)
   for it in range(its):
        H=(Z*np.tile(w/k/y/2,2))@Z.T
        e,u=np.linalg.eigh(H[:n,:n]);q,l=np.linalg.eigh(H[n:,n:])
        if e[-1]>q[-1]:u0=np.r_[u[:,-1],np.zeros(len(W))]
        else:u0=np.r_[np.zeros(n),l[:,-1]]
        val=((u0@Z)**2).reshape(2,-1).mean(0)
        y=((it+1)*y+2*val)/(it+3);U=((it+1)*U+2*np.outer(u0,u0))/(it+3)
   V=extract(cc,U)
   print(j,h0,np.exp((w/k)@np.log(y)/2),flush=True)
   return V
if __name__=='__main__':
 tab={}
 for h0 in (1.5,2.,2.5,3.,3.5,4.):
    tab[str(h0)]=[optO(aa,1,h0),optO(ab,2,h0)]
    Path('tmp/exploration/omrows.json').write_text(json.dumps(tab))

