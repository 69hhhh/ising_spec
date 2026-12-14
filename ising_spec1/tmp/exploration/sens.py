from mfit import *
from dualc import phi
import dualc
def sensitivity(n):
 words,scal,g,_=read(n);S=list(scal);l=len(S);N=len(words)
 dualc.scal=scal
 B=mp.inverse(mp.cholesky(g));I=mp.eye(N)
 t=optimize(n,0,0)
 v=mp.matrix(list(t))
 for k in range(20):
  y=mp.matrix([mp.fprod(v[S.index(i)] for i in w) for w in words])
  D=mp.matrix([[y[i]*w.count(s)/v[j] for j,s in enumerate(S)] for i,w in enumerate(words)])
  Z=B*D;w=B*y;cov=(Z.T*Z)**-1
  step=cov*Z.T*w
  if mp.norm(step)<1e-45:break
  v-=step
 v0=2*mp.cos(mp.pi/30)
 def P(u,case,c=v0):
  r=dualc.curves(u,case,c)
  return B*mp.matrix([mp.fprod(r[i]*v[S.index(i)] for i in w) for w in words])
 p=P(phi,0);ep=mp.mpf('1e-35')
 print('p',mp.nstr(mp.norm(p),10))
 for c in [0,1,2]:
  a=(P(phi+ep,c)-p)/ep
  d=(P(phi,c,v0+ep)-p)/ep
  e=mp.matrix([[P(phi,c)[i] for i in range(N)]])
  print(c,'norm',mp.nstr(mp.norm(a),6),mp.nstr(mp.norm(d),6),'ind',mp.nstr(mp.norm(a-d*mp.fdot(a,d)/mp.fdot(d,d)) if c==2 else mp.norm(a),6))
 L=np.array((B*mp.diag([mp.fprod(dualc.curves(phi,0)[i]*v[S.index(i)] for i in w) for w in words])).tolist(),float)
 print('max',abs(L).max(),'Jac',np.linalg.norm(L@np.array([[w.count(s) for s in S] for w in words]),axis=0))
 print('tangent',np.linalg.norm(L@np.array([sum(w)/7 for w in words])))
if __name__=='__main__':sensitivity(int(sys.argv[1]))

