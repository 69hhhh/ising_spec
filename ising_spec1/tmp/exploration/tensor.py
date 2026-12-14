from dualc import *
def measure(n):
 words,scal,g,_=read(n);S=list(scal);l=len(S);N=len(words)
 B=mp.inverse(mp.cholesky(g));I=mp.eye(N)
 for ix in [0,1]:
  t=optimize(n,ix,0)
  v=mp.matrix(list(t))
  for k in range(30):
   y=mp.matrix([mp.fprod(v[S.index(i)] for i in w) for w in words])
   D=mp.matrix([[y[i]*w.count(s)/v[j] for j,s in enumerate(S)] for i,w in enumerate(words)])
   Z=B*D;w=B*y;cov=(Z.T*Z)**-1
   step=cov*Z.T*w
   if mp.norm(step)<1e-45:break
   v-=step
  print('target',ix,mp.nstr(v,18))
  def P(x):return mp.matrix([[mp.fprod([x[j]**w.count(s) for j,s in enumerate(S)])] for w in words])
  for k in [0,1,2,3,5]:
   A=mp.matrix([list(I[0,:])]+[list(I[i,:]-v[j]*I[words.index(w[1:]),:]) for i,w in enumerate(words) if w and (j:=S.index(w[0]))<k])
   if k==0:A=mp.matrix([list(I[0,:])]+[list(I[i,:]) for i,w in enumerate(words) if w and all(s==7 for s in w)])
   R=(A*g*A.T)**-1
   z=g*A.T*R*A*y;C=g-g*A.T*R*A*g
   m=(y.T*A.T*R*A*y)[0]
   eps=mp.sqrt(1/mp.mpf(['.929895','.0207'][ix])-m)
   print('k',k,'cond',mp.nstr(m,8),'div',*[mp.nstr(eps*mp.sqrt(C[words.index((s,)),words.index((s,))])/abs(v[j]),4) for j,s in enumerate(S)])
  if ix==0:
   v0=v
   for j in range(1,6):
    x=mp.matrix(v0);x[0]+=2e-6
    F=mp.matrix([list(I[0,:])]+[list(I[i,:]-x[r]*I[words.index(w[1:]),:]) for i,w in enumerate(words) if w and (r:=S.index(w[0]))<j])
    print(j,mp.nstr(((F*g*F.T)**-1)[0,0],6))
if __name__=='__main__':measure(int(sys.argv[1]))

