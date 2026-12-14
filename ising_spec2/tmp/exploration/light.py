from mass_matrix import *
import math
import mpmath as mp
import numpy as np
mp.mp.dps=100
def matrix(a):
 return mp.matrix([[mp.mpf(str(r)) for r in u] for u in a.tolist()])
def gram(v,n):
 a=[]
 for j in range(n+1):
    a.extend([x*(4**(n-j))*(fac(n)//fac(j)) for x in v])
    if j<n:v=f.L(n-j,-1,v)
 return a
def lower(n,v):
 # T acting on momentum p at output xp, x<1
 w=[v]
 for j in range(1,n-1):
    a=f.L(n,-j,v)
    w.append(f.climb(n-j,n,a))
 return w
def core(n):
 raw=json.loads(Path('data/words40.json').read_text())
 w,W,d=columns(n)
 U=Mat([gram(z,n) for z in W])
 G=U*U.transpose()
 M=QM([[Q(G[i,j]*d[0]**2,G[0,0]*d[i]*d[j]) for j in range(len(d))] for i in range(len(d))])
 h=json.loads(Path('data/mass40.json').read_text())
 J=[h['words'].index(r) for r in w]
 H=mp.matrix([[mp.mpf(h['H'][i][j]) for j in J] for i in J])*mp.mpf('11.042786667')*8/15
 L=mp.cholesky(matrix(M))**-1
 e,O=mp.eigsy(L*H*L.T)
 a=O[:,:2].T*L
 for i in range(2):
    if (a*matrix(M))[i,0]<0:a[i,:]=-a[i,:]
 print('weights',n,[float(t) for t in (a*matrix(M))[:,0]],'mass',list(map(float,e[:2,:])),flush=True)
 vec=[]
 for j in range(2):
    u=mp.matrix(W).T*mp.matrix([a[j,i]/d[i] for i in range(len(d))])
    vec.append([int(x*10**100/max(abs(z) for z in u)) for x in u])
 return vec
def details(n,V):
 P=Mat([gram(z,n) for z in V])
 G=P*P.transpose()
 T=Mat([gram(a,n) for v in V for a in lower(n,v)])
 H=P*T.transpose()
 def pol(i,j):
    d=mp.sqrt(mp.mpf(str(G[i,i]))*mp.mpf(str(G[j,j])))
    A=[mp.mpf(str(H[i,j*(n-1)+l]))/d/(4**(l+1)*fac(l+1) if l else 1) for l in range(n-1)]
    def value(x):
      x=mp.mpf(x)
      return A[0]*x**(n-1)*(x+n*(1-x))+sum(A[i]*x**(n-1-i)*(1-x)**(i+1) for i in range(1,n-1))
    return value
 return [[pol(i,j) for j in range(len(V))] for i in range(len(V))]
def run(n):
    V=core(n)
    V.append(f.climb(2,n,f.L(0,2,[1])))
    H=details(n,V)
    for x in [.025,.04,.05,.065,.08,.1,.12,.15,.2,.25,.3,.5,.8,.95,1]:
      y=1/(x*1.618034**2)
      s=(1-x)*(1-1.618034**2*x)/(-x)
      c=15/8*9*1.618034**.5/5.335*(1-x)**2/(s*x) if s else 1
      print('x',x,'s',round(s,4),'f',round(float(H[0][1](x)),6),'L',round(float(H[0][1](x))/c,6),'T',round(float(H[2][2](x)),6),'swap',round(float(H[1][0](1/y)/y/x)/c,6) if y>1 else '-',flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
