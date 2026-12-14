from corr import *
from scipy.fft import dct
def test(q,t=.2,e=.14,cut=10.63,width=.4,m=8.33,A=5.335,fig=False):
 D=4096
 def E0(x):return m-np.log((1+x)*.5)/t
 def R(E):return np.exp(-e*(E-m))*(1-np.exp(-.3*(E-A)))
 def wt(E,P):return np.sqrt(E*(E/9+.09*P))
 z=E0(np.cos((np.arange(D)+.5)*np.pi/D))
 y=np.where(z>=cut,0.,np.where(z<=cut-width,1.,np.sin((cut-z)/width*np.pi/2)**2))
 w=dct(ev(q,z)/R(z)*y)/D
 w[0]*=.5
 if fig:print('g',q,'cheb',w[:35])
 z=np.r_[np.arange(8.33,15,.003),np.arange(15,60,.04),np.arange(60,500,.3)]
 x=2*np.exp(-t*(z-m))-1
 v=ev(q,z)
 vals=[]
 norms=[]
 for P in [2,4,8,16,32,64,128]:
  n=int((12.6*P-6)/np.arccosh(1+2*np.exp(t*m)))
  u=R(z)*np.polynomial.chebyshev.chebval(x,w[:n+1])
  b=max(abs((v-u)*wt(z,P)))
  mean=np.sqrt(.023*(.60+.09*P)*.00161)
  norms.append([n,b*1e4*mean])
  vals.append(max(abs((v-u)*wt(z,P)))*1e4*mean)
  if P>2:vals[-2]+=np.max(abs((u-u0)*wt(z,P)))*1e4*mean
  u0=u
 if fig:print('starts',norms)
 return np.round(vals,3)
if __name__=='__main__':
 for p in [2e-7,5e-7]:
  q=go(p,10.64)
  for t in [.12,.18,.23,.28,.35,.46]:
   print(t,test(q,t,.18,10.64,.24,fig=(t==.23)))

