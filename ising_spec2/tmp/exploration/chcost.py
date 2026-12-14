from adhard import *
import interad as ii
import mpmath as mp
m=4.404908579981566*(9/(2*np.pi))**(8/15)
mu=1.27758227*(9/(2*np.pi))**(1/15)
F=ii.F*mu/2.45
r=ii.r
j0=np.pi/30
cn=675*81/8
print("mass",m,"mu",mu,"prob",cn/(2*np.pi)*F[1:]**2/(m*r[1:])**4)
def Gnorm(v):return float(mp.fdot(v,G**-1*v))
def rel(i):
 return [mp.mpf(1),u,2*mp.cos(mp.pi/30),4*mp.cos(mp.pi/5)*mp.cos(7*mp.pi/30)][i-1]
def single(i,k):
 return [1,2*mp.cos(k*mp.pi/5)/mp.phi**k,2*mp.cos(k*mp.pi/30)/rel(3)**k,4*mp.cos(k*mp.pi/5)*mp.cos(7*k*mp.pi/30)/rel(4)**k][i-1]
def singlevec(i):
 return mp.matrix([mp.fprod(single(i,k) for k in w) for w in words])
P=mp.cholesky(M-28*G)**-1
B0=np.zeros((n,n))
for i in range(1,5):
 y=mp.matrix([p*q for p,q in zip(a,singlevec(i))]);hy=P*y
 J=np.array(hy.tolist(),float)
 pi=cn/(2*np.pi)*F[i]**2/(m*r[i])**4
 B0+=J@J.T*pi*((m*r[i])**2-28)
 print('atom',i,pi,Gnorm(y)*pi,(J.T@J)[0,0]*pi*((m*r[i])**2-28))
print('eig',np.linalg.eigvalsh(B0)[-4:])
class Channel:
 def __init__(self,i,l,pole,angle,ix,zero=True):
   ri,rl=r[i],r[l]; self.ix=ix
   t=(ri+rl)**2;self.t=t;s0=(ri-rl)**2;self.S=t/co**2
   self.h=cn*2*np.pi*ri*rl/t*(1-28/(m*m*self.S))/np.sqrt(1-s0/self.S)/(2 if i==l else 1)
   X=(1+(ri**2-rl**2)/self.S+np.outer([1,-1],np.sqrt((1-t/self.S)*(1-s0/self.S))))/2
   h2=2*ri*rl
   self.rad=ri**2+rl**2+h2*np.cos(j0*np.array(angle))
   self.poles=p=z(self.rad/t);self.zero=zero
   # pole with 0 => unknown, -1 => known zero
   yc=np.array([F[j]*np.sqrt(abs(ii.res(l,b)))*np.sin(j0*b)*np.sqrt(ri*rl)/(np.pi*m) if j>0 else 0 for j,b in zip(pole,angle)])
   if l==1:yc*=-1
   c=np.array([np.sqrt((1+x)/2)*np.prod(dist(x,p[p!=x]))/(4*t*(1-x)/(1+x)**3*(1-x*x)*(x if zero else 1)) for x in p])
   if not zero:
    c=np.r_[c,np.sqrt(.5)*np.prod(-p)]
    yc=np.r_[yc,-m*rl*8/(9*15)]
    p=np.r_[p,0]
   self.p=p[ix];self.yc=yc;self.c=c
   self.b=(c*yc)[ix]
   self.pi=(1-self.p[:,None]**2)/(1+self.p[:,None]**2-2*self.p[:,None]*np.cos(v))*(w/k)
   self.H=np.linalg.inv(1/(1-np.outer(self.p,self.p)))
   import adhard as ad
   ad.R4=singlevec(l)
   self.Z=ad.Zmake(a,X)
 def test(self,Q):
   h=len(Q);Z=self.Z;QZ=(Q@Z.reshape(h,-1)).reshape(Z.shape)
   Y=np.maximum((Z*QZ).sum(0).mean(0),1e-20)
   y=self.b*np.exp(.5*self.pi@np.log(Y*self.h))
   u=self.H@y
   cost=y@u
   M=(Z*((u*y)@self.pi/(2*Y))).reshape(h,-1)@Z.reshape(h,-1).T
   return cost,M
aa=Channel(1,1,[1,2,3],[20,12,2],[0,1,2,3],False)
ab=Channel(1,2,[1,2,3,4],[24,18,14,8],[0,1,2,3])
adg=Channel(1,4,[2,3,4,0,5,-1],[25,21,17,15,11,7],[0,1,5])
for c in [aa,ab,adg]:print('channel',c.yc,c.test(np.eye(n)/n)[0],c.test(Qopt)[0])
def opt(channels,atom=0,N=500):
 Q=np.eye(n)/n
 for i in range(N):
    out=[c.test(Q) for c in channels]
    A=sum(x for v,x in out)+atom*B0
    e,U=np.linalg.eigh(A)
    if i in [1,10,50,100,N-1]:
       print(i,'bound',sum(v for v,x in out)+np.sum(atom*Q*B0),'max',e[-1],'parts',[v for v,x in out],flush=True)
    Q=((i+3)*Q+2*np.outer(U[:,-1],U[:,-1]))/(i+5)
 return Q
if __name__=='__main__':
 for k0 in [0,1]:
    opt([aa,ab,adg],k0)
    adg.p=adg.poles[[0,1,4]]
    adg.pi=(1-adg.p[:,None]**2)/(1+adg.p[:,None]**2-2*adg.p[:,None]*np.cos(v))*(w/k)
    adg.H=np.linalg.inv(1/(1-np.outer(adg.p,adg.p)))
    opt([aa,ab,adg],k0)
    adg.p=adg.poles[[0,1,5]]
    adg.pi=(1-adg.p[:,None]**2)/(1+adg.p[:,None]**2-2*adg.p[:,None]*np.cos(v))*(w/k)
    adg.H=np.linalg.inv(1/(1-np.outer(adg.p,adg.p)))

