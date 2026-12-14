from probe import *
from probe import __dict__ as dd
import math
n=len(words)
data=json.loads(Path(f'data/mass40.json').read_text())
M=S*mp.matrix([[mp.mpf(el) for el in row] for row in data["H"]])*S*mp.mpf('11.042786667')*8/15
s7=json.loads(Path('data/seventh.json').read_text())
def see(t):return S*mp.matrix([[mp.mpf(el) for el in row] for row in s7[t]])*S
T1=see('shift')/h[7]
T2=see('square')/h[7]**2
Z0=mp.cholesky(G)**-1
C=lambda M:np.array(M.tolist(),float)
J=C(Z0*T1*Z0.T);U=C(Z0*T2*Z0.T)
print('Z',np.linalg.eigvalsh(J)[-5:])
for r0 in [-2.1e-6,-1.96e-6,-1.94e-6,-1.9e-6,-1.e-6,0,1.e-6]:
    P=T2-2*(1+mp.mpf(r0))*T1+(1+mp.mpf(r0))**2*G
    aa,bb=mp.eigsy(Z0*P*Z0.T)
    print('eig',r0,mp.nstr(aa[0],7),mp.nstr(aa[1],7),mp.nstr(aa[n-1],7))
    Y=bb[:,0]
    print('hyp',mp.nstr(1+mp.mpf(r0)-mp.fdot(Y,Z0*T1*Z0.T*Y),9))
def basis(W):
   return mp.cholesky(W)**-1
def supp():
    B=mp.matrix(n,39)
    for i,l in enumerate(words):
      for j in range(1<<len(l)):
        k=sum(s for h,s in enumerate(l) if j>>h&1)
        r=mp.fprod(R[words.index((s,)),words.index((s,))] for h,s in enumerate(l) if not j>>h&1)
        for h in range(39-sum(l)):
            B[i,k+h]+=r*math.comb(38-sum(l),h)/math.comb(38,k+h)
    return B
B0=supp()
AtX=np.array([math.comb(38,j)*X.flatten()**j*(1-X.flatten())**(38-j) for j in range(39)])
def getZ(L,y):
    return (C(L*mp.diag(y)*B0)@AtX).reshape(n,2,N)
L=basis(M-28*G)
amp=np.sqrt(s*m**2-28)
zz=getZ(L,a)
Q=search(zz*amp)
e,VV=np.linalg.eigh(Q)
print('q',e[-6:])
def sens(y):
    z=getZ(L,y)
    def size(z):return np.sqrt(np.sum(z*(Q@z.reshape(n,-1)).reshape(z.shape),axis=(0,1))/2)
    p=size(z)/size(zz)
    print('rel',min(p),max(p),np.median(p))
sens(D*c*mp.mpf('.000004'))
sens((G-V*t*G)[:,2]*mp.mpf('1.e10'))
print('condition',mp.nstr(mp.norm(Z0),6))
