from dualc import *
def refine(n):
 words,scal,g,_=read(n);B=mp.inverse(mp.cholesky(g))
 S=list(scal)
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
  print('opt',ix,mp.nstr(mp.norm(w)**-2,13),mp.nstr(mp.norm(step),5),k)
  dev=mp.sqrt(1/mp.mpf(['.929895','.0207'][ix])-mp.norm(w)**2)
  for i,s in enumerate(S):
   R=mp.matrix([int(i==j)/v[i]-int(j==0)*s/(7*v[0]) for j in range(len(S))])
   print('power',s,'rel dev',mp.nstr(mp.sqrt(cov[i,i])*dev/abs(v[i]),5),'ratio dev',mp.nstr(dev*mp.norm(R.T*cov*R)**.5,6),'center',mp.nstr(v[i],30))
  if not ix:vA=v
 vB=v
 for j,s in enumerate(S):
  r=vB[j]/vA[j]*((vA[0]/vB[0])*2*mp.cos(7*mp.pi/5)/phi**7)**(mp.mpf(s)/7)
  print('factor',s,mp.nstr(r*phi**s/(2*mp.cos(s*mp.pi/5))-1,7))
if __name__=='__main__':refine(int(sys.argv[1]))

