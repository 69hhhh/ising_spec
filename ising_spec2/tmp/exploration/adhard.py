from probe import *
import math
from scipy.special import comb
B,C,D4=r[1:]
D4=float(D4)
T=(1+D4)**2;s0=(1-D4)**2; z0=z(s0/T)
s=T/co**2
n=len(words)
data=json.loads(Path(f'data/mass40.json').read_text())
M=S*mp.matrix([[mp.mpf(el) for el in row] for row in data["H"]])*S*mp.mpf('11.042786667')*8/15
R4=mp.matrix([mp.fprod(4*mp.cos(k*mp.pi/5)*mp.cos(7*k*mp.pi/30)/(4*mp.cos(mp.pi/5)*mp.cos(7*mp.pi/30))**k for k in r) for r in words])
rad=np.array([B,C,D4,np.sqrt(1+D4**2),2*B*np.cos(4*np.pi/30),B*C])
poles=z(rad**2/T)
L=mp.cholesky(M-28*G)**-1
X=(1+(1-D4**2)/s + np.outer([1,-1],np.sqrt((1-T/s)*(1-s0/s))))/2
def Zmake(y,xi=X):
 from numpy.polynomial import polynomial as npp
 def pol(i):
    w=words[i]
    p=[mp.mpf(1)]
    for j in w:
        q=[R4[words.index((j,))]*math.comb(j,k)*(-1)**k for k in range(j+1)]
        q[-1]+=1
        p=npp.polymul(p,q)
    return [y[i]*val for val in p]+[mp.mpf(0)]*(38-sum(w))
 P=L*mp.matrix([pol(i) for i in range(len(words))])
 C=mp.matrix(39,39)
 for i in range(39):
    for j in range(i+1): C[j,i]=mp.mpf(math.comb(i,j))/math.comb(38,j)
 Y=np.array((P*C).tolist(),float)
 out=Y@np.array([math.comb(38,j)*xi.flatten()**j*(1-xi.flatten())**(38-j) for j in range(39)])
 return out.reshape(len(words),2,N)
Z=Zmake(a)
def optimize(zj=0,method=1):
 h=len(Z);Q=np.eye(h)/h
 w1=w/k*(1-zj*zj)/(1+zj*zj-2*zj*np.cos(v))
 for i in range(500):
    QZ=(Q@Z.reshape(h,-1)).reshape(Z.shape)
    Y=(Z*QZ).sum(0)
    u=2/(1/Y).sum(0) if method==1 else Y.sum(0)/2
    deriv=w1*(u/2/Y**2 if method==1 else .5/u)
    M=(Z*(deriv)).reshape(h,-1)@Z.reshape(h,-1).T
    e,U=np.linalg.eigh(M)
    Q=((i+3)*Q+2*np.outer(U[:,-1],U[:,-1]))/(i+5)
 return Q,u
Qopt,Yopt=optimize(poles[0])
h0=675*81/8*2*np.pi*D4/T*(1-28/m**2/s)/np.sqrt(1-s0/s)
def O(x,Y=Yopt):
  return np.sqrt((1+x)/2)*np.exp(.5*((w/k)*np.log(Y*h0))@((1-x*x)/(1+x*x-2*x*np.cos(v))))
def dist(x,q):return (x-q)/(1-x*q)
def rescale(i,p=poles,Y=Yopt):
    x=poles[i]
    return O(x,Y)*np.prod(dist(x,p[p!=x]))/(4*T*(1-x)/(1+x)**3*x*np.sqrt(1-x*x))
if __name__=="__main__":
 print('poles',poles,z0)
 for how in [1,2]:
   qq,yy=optimize(poles[0],how)
   for skip in [[],[4],[5],[4,5],[3,4],[3,5]]:
     p=np.delete(poles,skip)
     print('method',how,'skip',skip,'maxResB',round(1/rescale(0,p,yy),6),'maxL',round(z0/np.prod(dist(z0,p))/O(z0,yy),6),'O',O(0,yy))

