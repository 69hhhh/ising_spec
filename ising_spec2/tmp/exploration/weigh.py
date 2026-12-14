from probe import *
import sys
n=int(sys.argv[1])
data=json.loads(Path(f'data/mass{n}.json').read_text())
ix=[words.index(tuple(el)) for el in data["words"]]
h1=mp.matrix([[mp.mpf(el) for el in row] for row in data["H"]])
Sd=mp.diag([S[i,i] for i in ix])
H=Sd*h1*Sd*mp.mpf('11.042786667')*8/15
J=mp.matrix([[G[i,j] for i in ix] for j in ix])
Z,L=makeZ(ix)
print("eigs", [mp.nstr(mp.sqrt(v),10) for v in mp.eigsy(L*H*L.T,eigvals_only=True)[:7]])
def powers(k):
     t0=mp.pi/30
     alpha={1:[0],2:[6,-6],3:[1,-1],4:[5,3,-9],5:[2,0,-2],6:[5,3,1,-11],7:[3,1,-1,-3],8:[4,2,0,-2,-4]}[k]
     r=mp.fsum(mp.cos(i*t0) for i in alpha)
     return mp.matrix([a[i]*mp.fprod(mp.fsum(mp.cos(j*t0*s) for j in alpha)/r**s for s in words[i]) for i in ix])
Y=np.array((L*H*L.T).tolist(),float)
ev,U=np.linalg.eigh(Y)
for k in range(1,9):
    v=np.array((L*powers(k)).tolist(),float).flatten()
    print('expected Christoffel',k,1/(v@v),'mass',np.sqrt(v@Y@v/(v@v)), 'overlap',np.round((U.T@v)[:6]/np.linalg.norm(v),4))
for k in range(4):
    print("ritz",k,ev[k], U[0,k]**2)
C0=5.32729**2
y=Y-C0*np.eye(len(ix))
P=U.T@Z.reshape(len(ix),-1)
P=P.reshape(Z.shape)
Q=search(P*np.sqrt((s[None,None,:]*m**2-C0)/(ev[:,None,None]-C0)))
for b0 in [8.58,9.11,10.4,10.6]:
 U1=U[:,2:]
 C=ev[2:]-b0**2
 if np.min(C)<=0:continue
 print('idealized',b0)
 search(P[2:]*np.sqrt((s[None,None,:]*m**2-b0**2)/C[:,None,None]))

