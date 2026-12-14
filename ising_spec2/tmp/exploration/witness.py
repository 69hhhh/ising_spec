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
rows=mp.diag([mp.sqrt(float(y)) for y in e[-9:]])*mp.matrix(VV[:,-9:].T.tolist())*L*S
out=[[int(mp.nint(10**55*v)) for v in row] for row in rows.tolist()]
Path('data/ab.json').write_text(json.dumps(out))
