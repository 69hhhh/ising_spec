from chcost import *
Q=opt([ab],0,300)
import adhard as ad
from scipy.special import roots_legendre
def eval(n0,x,y0):
 v0,w0=roots_legendre(n0);v0=(1+v0)*np.pi/2;w0=w0/2
 T=(1+u)**2;s0=(1-u)**2;S=T/np.cos(v0/2)**2
 h=cn*2*np.pi*u/T*(1-28/(m*m*S))/np.sqrt(1-s0/S)
 X=(1+(1-u*u)/S+np.outer([1,-1],np.sqrt((1-T/S)*(1-s0/S))))/2
 ad.N=n0;ad.R4=singlevec(2)
 Z=ad.Zmake(y0,X)
 Y=(Z*(Q@Z.reshape(n,-1)).reshape(Z.shape)).sum(0).mean(0)
 p=ab.p
 pi=(1-p[:,None]**2)/(1+p[:,None]**2-2*p[:,None]*np.cos(v0))*w0
 y=ab.b*np.exp(.5*pi@np.log(Y*h))
 print('quadrature',n0,min(Y),max(Y),y,y@ab.H@y)
for h0 in [350,730,1711,6000]:
 eval(h0,Q,a)
U=mp.cholesky(G)**-1
t7=json.loads(Path('data/seventh.json').read_text())
Z7=S*mp.matrix([[mp.mpf(x) for x in r0] for r0 in t7["shift"]])*S/h[7]
e,K=mp.eigsy(U*Z7*U.T)
v0=G*U.T*K[:,n-1]
v0/=v0[0]
print('z7',e[n-1], float(Gnorm(v0)),float(Gnorm(v0-a)))
for r0 in [v0,mp.matrix([mp.fprod(v0[words.index((s,))] for s in w) for w in words]),c]:
 print('norm',Gnorm(r0))
 eval(780,Q,r0)
