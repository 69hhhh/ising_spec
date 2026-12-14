
from probe import *
import math
from fractions import Fraction
n=len(words)
def mpM(m):
    return mp.matrix([[mp.mpf(str(el)) for el in row] for row in m])
data=json.loads(Path('data/mass40.json').read_text())
M=S*mpM(data["H"])*S*mp.mpf('11.042786667')*8/15
s7=json.loads(Path('data/seventh.json').read_text())
def see(t):return S*mpM(s7[t])*S
T1=see('shift')/h[7]
T2=see('square')/h[7]**2
ix=[i for i,w0 in enumerate(words) if (7,)+w0 not in words]
W=words+[(7,)+words[i] for i in ix]
I=mp.matrix([[int(i==j) for j in ix] for i in range(n)])
G7=mp.matrix(len(W))
G7[:n,:n]=G;G7[:n,n:]=T1*I;G7[n:,:n]=I.T*T1;G7[n:,n:]=I.T*T2*I
def bern(W,d=45):
    B=mp.matrix(len(W),d+1)
    for i,l in enumerate(W):
      for j in range(1<<len(l)):
        k=sum(s for h,s in enumerate(l) if j>>h&1)
        r=mp.fprod(R[words.index((s,)),words.index((s,))] for h,s in enumerate(l) if not j>>h&1)
        for h in range(d+1-sum(l)):
            B[i,k+h]+=r*math.comb(d-sum(l),h)/math.comb(d,k+h)
    return B
def cv(z):return np.array(z.tolist(),float)
def evals(W,D,shells=2):
    ratios=lambda k:mp.matrix([mp.fprod(2*mp.cos(j*k*mp.pi/30)/(2*mp.cos(k*mp.pi/30))**j for j in w) for w in W])
    U0=mp.cholesky(D)**-1
    tiers=[mp.matrix([1]*len(W)),ratios(6),ratios(1)]
    Ls=[U0*mp.diag(v) for v in tiers[:shells]]
    counts=mp.matrix([a[words.index((j,))] for j in slist])
    def vals(t):return mp.matrix([mp.fprod(t[slist.index(j)] for j in w) for w in W])
    for _ in range(25):
        b=vals(counts)
        J=mp.matrix([[b[i]*w0.count(j)/counts[l] for l,j in enumerate(slist)] for i,w0 in enumerate(W)])
        u0=mp.matrix(len(slist));u1=mp.matrix(len(slist),1)
        for s0,L in enumerate(Ls):
            v=L*b;U=L*J
            u0+=U.T*U/(1+26*s0)
            u1+=U.T*v/(1+26*s0)
        step=mp.lu_solve(u0,u1)
        if _%4==0:print('cost',_,[mp.nstr(mp.norm(L*b),9) for L in Ls],mp.nstr(mp.norm(step),8),flush=True)
        counts-=step
    return vals(counts),U0
def ordinary(D,Wy,K):
    return mp.cholesky(D)**-1*mp.diag(K)
def getZ(L,W,d=45):
    AtX=np.array([math.comb(d,j)*X.flatten()**j*(1-X.flatten())**(d-j) for j in range(d+1)])
    return (cv(L*bern(W,d))@AtX).reshape(len(W),2,N)
def opt(Z,R,its=500):
    idx=np.arange(len(Z));z=[z.reshape(len(z),-1) for z in [Z,R]]
    Q=[np.eye(len(z0))/len(z0)/2 for z0 in z]
    for i in range(its):
        Y=sum((u0*(q0@u0)).sum(0).reshape(2,-1).mean(axis=0) for q0,u0 in zip(Q,z))
        val=[np.linalg.eigh((u0*np.tile(w/Y/2,2))@u0.T) for u0 in z]
        k=int(val[0][0][-1]<val[1][0][-1])
        q=val[k][1][:,-1]
        if i in [0,20,100,its-1]:
            loss=F/np.sqrt(geom(A*Y))*b[-1]
            print(i,loss,'traces/eig', [round(np.trace(u0),4) for u0 in Q],[round(v[0][-1],6) for v in val],flush=True)
        Q=[i*q0/(i+2) for q0 in Q]
        Q[k]+=2*np.outer(q,q)/(i+2)
    return Q
if __name__=='__main__':
    K,L=evals(W,G7)
    g=getZ(L*mp.diag(K),W)
    search(g)
    z=getZ(ordinary(M-28*G,words,K[:n,:]),words)*np.sqrt(s*m**2-28)
    Q=opt(g,z)


