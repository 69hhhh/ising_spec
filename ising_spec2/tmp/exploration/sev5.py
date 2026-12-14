from charged import *
from ests import *
import adhard as ad
import charged
from scipy.linalg import block_diag
W=charged.W
def ch2(cc,j,a0,P7):
   ad.R4=singlevec(j)
   sa=cc.S
   X0=(1+(1-r[j]**2)/sa +np.outer([1,-1],np.sqrt((1-cc.t/sa)*(1-(1-r[j])**2/sa))))/2
   X0=X0.flatten()
   deg=45
   mat=mp.matrix(len(W),deg+1)
   for i,l in enumerate(W):
      for q in range(1<<len(l)):
        k0=sum(s for h,s in enumerate(l) if q>>h&1)
        r0=mp.fprod(single(j,t) for h,t in enumerate(l) if not q>>h&1)
        for h0 in range(deg+1-sum(l)):
            mat[i,k0+h0]+=r0*math.comb(deg-sum(l),h0)/math.comb(deg,k0+h0)
   AtX=np.array([math.comb(deg,q)*X0**q*(1-X0)**(deg-q) for q in range(deg+1)])
   Z7=(cv(P7*mp.diag(a0)*mat)@AtX).reshape(len(W),2,N)
   cc.Z=np.concatenate([cc.Z,Z7/np.sqrt(m*m*sa-28)])
   return cc
def cost(cc,Q):
 Z=cc.Z
 h=len(Z);QZ=(Q@Z.reshape(h,-1)).reshape(Z.shape)
 Y=np.maximum((Z*QZ).sum(0).mean(0),1e-20)
 y=cc.b*np.exp(.5*cc.pi@np.log(Y*cc.h))
 z=cc.H@y
 E=y@z
 M=(Z*((z*y)@cc.pi/(2*Y))).reshape(h,-1)@Z.reshape(h,-1).T
 return E,M,y*z
def eval5(cset,steps=200):
 Q=np.eye(n+len(W))/(n+len(W))
 for it in range(steps):
    out=[cost(c0,Q) for c0 in cset]
    A=sum(x for v,x,y in out)
    e,U=np.linalg.eigh(A[:n,:n]);f0,K=np.linalg.eigh(A[n:,n:])
    if e[-1]>f0[-1]:w0=np.r_[U[:,-1],np.zeros(len(W))]
    else:w0=np.r_[np.zeros(n),K[:,-1]]
    if it in [steps-1]:
       print('cost7',it,'bound',sum(v for v,x,y in out),'max',round(float(e[-1]),4),round(float(f0[-1]),4),'traceM',round(np.trace(Q[:n,:n]),3),'weights',[np.round(y,3) for v,x,y in out],flush=True)
    Q=((it+3)*Q+2*np.outer(w0,w0))/(it+5)
 return Q
if __name__=='__main__':
 a0,P7=evals(W,G7)
 a1=a0[:n,:]
 for c0,j,ix in [(adg,4,[0,1,4]),(adg,4,[0,1,5]),(ab,2,[0,1,2])]:
    cc=sub(c0,j,ix,a1)
    if j==4:cc.b[-1]=0
    o,q0=opt2([cc],0,150);print("base",o,end=' ');ell(cc,q0)
    cc=ch2(cc,j,a0,P7)
    Q0=eval5([cc])
    if j==4:
       cc.b[1]*=.92
       eval5([cc])

