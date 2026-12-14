import mpmath as mp,numpy as np, json
from pathlib import Path
mp.mp.dps=100
d=json.loads(Path("../ising_spec1/tmp/fusion_gram.json").read_text())
words=list(map(tuple,d['words']));slist=sorted({s for w in words for s in w})
G=mp.matrix([[mp.mpf(x) for x in row] for row in d['g']])
h={s:G[0,words.index((s,))]/mp.mpf(".944") for s in slist}
h[7]=mp.mpf(".72478146")
S=mp.diag([1/mp.fprod(h[s] for s in w) for w in words])
G=S*G*S
t=mp.matrix([([int(i==0) for i in range(len(words))])]+[[int(i==j)-int(words[i]==w[1:]) for i in range(len(words))] for j,w in enumerate(words) if w and w[0]==7])
V=G*t.T*(t*G*t.T)**-1
c=V[:,0]
D=V*mp.matrix([[0]*len(words)]+[[int(words[i]==w[1:]) for i in range(len(words))] for j,w in enumerate(words) if w and w[0]==7])
u=mp.phi
R=mp.diag([mp.fprod(2*mp.cos(s*mp.pi/5)/u**s for s in w) for w in words])
# approximate first shell using B data projection
E=mp.matrix([[int(i==j) for i in range(len(words))] for j,w in enumerate(words) if not w or w[0]>7])
def res(t):
 a=(mp.eye(len(words))-t*D)**-1*c
 y=R*a
 return mp.fdot(y,G**-1*y)
K=G**-1
a1=D*c
print("errors before",mp.nstr(mp.fdot(c,K*c),10),mp.nstr(mp.fdot(R*c,K*R*c),10))
dt=-mp.fdot(R*a1,K*R*c)/mp.fdot(R*a1,K*R*a1)
print('dt',dt)
for _ in range(3):
 H=(mp.eye(len(words))-dt*D)**-1
 a=H*c
 a1=H*D*a
 dt-=mp.fdot(R*a1,K*R*a)/mp.fdot(R*a1,K*R*a1)
print("dt after",dt,mp.nstr(mp.fdot(a,K*a),10),mp.nstr(mp.fdot(R*a,K*R*a),10))
for s in slist:print(s,mp.nstr(a[words.index((s,))]*h[s],25))
def z(x):return (1-np.sqrt(1-x))/(1+np.sqrt(1-x))
u=float(u)
m=5.33
T=(1+u)**2
s0=(1-u)**2
z0=z(s0/T)
r=np.array([1,u,2*np.cos(np.pi/30),2*u*np.cos(7*np.pi/30)])
b=(z(r**2/T)-z0)/(1-z(r**2/T)*z0)
print('b',b)
F=z0/np.prod(b)*np.sqrt(1/(1-z0**2))
print('F',F)
from scipy.special import roots_legendre
N=350
x,w=roots_legendre(N);v=(x+1)*np.pi/2;w=w/2
co=np.cos(v/2)
s=T/co**2
k= (1-z0**2)/(1+z0**2-2*z0*np.cos(v));w*=k
A=675*81/8*2*np.pi*u/m**2/s**2/co/np.sqrt(1-s0/s)
def geom(Y):return np.exp(np.dot(w,np.log(Y)))
print('scale', np.sqrt(geom(A)),F/np.sqrt(geom(A)))
X=(1+(1-u*u)/s + np.outer([1,-1],np.sqrt((1-T/s)*(1-s0/s))))/2
def makeZ(ix,exact=True):
 L=mp.cholesky(mp.matrix([[G[i,j] for i in ix] for j in ix]))**-1
 import math
 from numpy.polynomial import polynomial as npp
 def pol(i):
    w=words[i]
    p=[mp.mpf(1)]
    for j in w:
        q=[R[words.index((j,)),words.index((j,))]*math.comb(j,k)*(-1)**k for k in range(j+1)]
        q[-1]+=1
        p=npp.polymul(p,q)
    return [a[i]*val for val in p]+[mp.mpf(0)]*(38-sum(w))
 P=L*mp.matrix([pol(i) for i in ix])
 from scipy.special import comb
 C=mp.matrix(39,39)
 for i in range(39):
    for j in range(i+1): C[j,i]=mp.mpf(math.comb(i,j))/math.comb(38,j)
 B=np.array((P*C).tolist(),float)
 out=B@np.array([math.comb(38,j)*X.flatten()**j*(1-X.flatten())**(38-j) for j in range(39)])
 return out.reshape(len(ix),2,N),L
def search(Z):
 h=len(Z);Q=np.eye(h)/h
 for i in range(300):
    QZ=(Q@Z.reshape(h,-1)).reshape(Z.shape)
    Y=.5*(Z*QZ).sum((0,1))
    M=(Z*(w/Y/2)).reshape(h,-1)@Z.reshape(h,-1).T
    e,U=np.linalg.eigh(M)
    if i in (0,20,299):
        norm=F/np.sqrt(geom(A*Y))
        print('  ',h,i,e[-1],norm,'missing',norm*b, 'maxY',max(Y))
    Q=(i*Q+2*np.outer(U[:,-1],U[:,-1]))/(i+2)
 return Q
if __name__=="__main__":
 for deg in [15,22,29,33,36,38]:
    ix=[i for i,l in enumerate(words) if sum(l)<=deg]
    Z,L=makeZ(ix); Q=search(Z)

