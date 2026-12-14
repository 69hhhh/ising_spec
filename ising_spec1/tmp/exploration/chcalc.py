import sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
from ratio_charge import cl,check
from math import factorial as f
import sympy as S
import numpy as np
import scipy.linalg as la
from functools import cache
R=S.Rational
@cache
def mat(rows,cols):
 return S.Matrix(len(rows),len(cols),[c.get(i,0) for i in rows for c in cols])
def collect(rows,cols):
 return S.Matrix(len(rows),len(cols),[c.get(i,0) for i in rows for c in cols])
@cache
def x(n):
 return cl.states("NS",n)
@cache
def y(n):
 return cl.states("R",n)
@cache
def ww(n):
 return cl.bases("NS",n)[0][n]
@cache
def c(n):
 return collect(x(n),[cl.vir("NS",w) for w in ww(n)])
@cache
def b(n,r):
 return collect(y(r),[cl.B(w,r) for w in ww(n)])*S.diag(*[R(1,4**(len(w)+r)*f(r)) for w in ww(n)])
def move(name,m,k):
 return collect((x if name=='NS' else y)(m+k),[dict(cl.move(name,k,i)) for i in (x if name=='NS' else y)(m)])/4
def matrices(n):
 dn=len(x(n));r=n-1
 G=S.zeros(dn);mc=S.zeros(len(y(r)),dn)
 L=S.eye(dn)
 U=[None]*n;U[r]=S.eye(len(y(r)))
 for j in range(r-1,-1,-1):U[j]=U[j+1]*move('R',j,1)/(r-j)
 for m in range(n,-1,-1):
  if m!=n:L=move('NS',m,1).T*L/(n-m)
  if not len(x(m)):continue
  A=L*c(n)
  G+=A.T*A
  T=S.zeros(len(y(r)),len(x(m)))
  for j in range(n):
   T+=(-1)**j*(U[j]*b(m,j))
  mc+=(-1)**(n-m)*T*(c(m).inv()*A)
 metric=S.diag(*[R(1,2) if len(v)%2 else 1 for v in y(r)])
 H=-b(n,r).T*metric*mc
 check(H==H.T)
 return G,4*(2*n-1)*H
def calc(n):
 G,H=matrices(n)
 print(n,len(x(n)),H[0,0]/G[0,0],flush=True)
 if n==2:print(G,H)
 check(H[0,0]/G[0,0]==R(45,8))
 C=G.inv()*H
 vals=sorted([e.real for e in np.linalg.eigvals(np.array(C,dtype=float))])
 print('mass',np.sqrt(4.5*1.309*np.array(vals[:6])),flush=True)
 return G,H
if __name__=='__main__':
 for n in range(2,17,2):calc(n)

