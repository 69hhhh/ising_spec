from certificate import *
import mpmath as mp, numpy as np
mp.mp.dps=100
w,H=getH(40)
J=[i for i,r in enumerate(w) if sum(r)<=31]
R=[ww.index((7,)+ww[i]) for i in J]
def mat(M,I,J):
 return mp.matrix([[mp.mpf(str(M[i,j])) for j in J] for i in I])
G0=mat(G,J,J)
H0=mat(H,J,J)*mp.mpf(str(hmax))
T0=mat(G,J,R)/mp.mpf('.72478146')
T2=mat(G,R,R)/mp.mpf('.72478146')**2
L=mp.cholesky(G0)**-1
C=lambda m:np.array((L*m*L.T).tolist(),float)
U=C(H0)
X=C(T0);Y=C(T2)
assert np.max(abs(X-X.T))<1.e-12
W=np.eye(len(J))
def trial(s,lev=13.91,a0=.01562):
 d=(lev**2-4*5.32729**2)/(a0-s)**2
 P=U+d*(Y-2*s*X+s*s*W)
 e,V=np.linalg.eigh(P)
 return e,V
if __name__=='__main__':
 for s in [-.01,-.004,-.002,-.001,-.0005,0,.001,.005]:
    e,V=trial(s)
    print(s,e[:5],(V.T@X@V).diagonal()[:4],(V.T@U@V).diagonal()[:4])

