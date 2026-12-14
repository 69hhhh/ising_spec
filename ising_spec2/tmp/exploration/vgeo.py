import numpy as np,itertools
from scipy.optimize import differential_evolution
m=2.956295201;B=1.61803398875;k=.7431448255
P=np.array(list(itertools.permutations(range(4))))
# enumerate trees
T=[]
E=np.eye(4);A=np.array([E[i]-E[j] for i,j in itertools.combinations(range(4),2)])
for ij in itertools.combinations(range(6),3):
 M=A[list(ij),:3]
 if abs(np.linalg.det(M))<1e-4:continue
 for l in itertools.product([1,-1],repeat=3):
  v=np.zeros((4,6))
  v[:3,list(ij)]=np.linalg.inv(M)@np.diag(l)
  T.append(v)
T=np.asarray(T)
def Q(X,gap,den=90):
 R=np.linalg.norm(A@X,axis=1)
 W=T@R
 W=W[(np.abs(W@A.T)<=R+1e-8).all(1)]
 ax=np.arange(den)*np.pi/den
 tt=np.stack([np.cos(ax),np.sin(ax)],1)@X.T
 x=tt[:,None,:]+W[None,:,:]
 y=tt[:,None,:]-W[None,:,:]
 def calc(x):
  g=np.argsort(x,axis=-1)
  d=np.diff(np.sort(x,axis=-1),axis=-1)
  return gap[g[:,:,0]]*d[:,:,0]+gap[g[:,:,0]+g[:,:,1]+4]*d[:,:,1]+gap[g[:,:,3]]*d[:,:,2]
 return (calc(x)+calc(y)).max()/2
def geom(v,q=np.array([-.602,.895])):
 a,b,j,o,f=v
 r=np.array([np.sin(a),np.cos(a)])*(1-j)
 h=np.array([np.sin(b),np.cos(b)])*j
 Y=h*np.array([-1,1])
 S=np.array([.5*f*(max(1-j,r@q)+max(j,h@q)),o])
 X=np.array([(S+r)/2,(S-r)/2,(-S+Y)/2,(-S-Y)/2])
 return X,r,h,S
def gap(a=2,d=2.618,s=2.753,t=2,u=2,b=2,e=2.618):
 return np.array([a,d,b,e,0,s,t,u,t,s])
def calc(v,gap,den=40):
 X,r,h,S=geom(v)
 obj=m*S[0]-(r[0]+h[0])*B/2+(r[1]+h[1])*k
 return obj/Q(X,gap,den)
if __name__=='__main__':
 for G in (gap(),gap(a=2.753),gap(d=2.753),gap(t=2.753),gap(t=2.753,u=2.753),gap(a=2.753,t=2.753,u=2.753),gap(d=2.753,t=2.753,u=2.753)):
  r=differential_evolution(lambda v:-calc(v,G),[(-1.5,.4),(-1.5,.4),(.01,.99),(-.3,.3),(.55,1)],tol=.0001,popsize=6,seed=42)
  print(G[:4],G[5:8],r.x,calc(r.x,G,180),flush=True)

