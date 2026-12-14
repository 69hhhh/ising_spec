import numpy as np,itertools
from scipy.optimize import linprog
from vgeo import A,gap
from scipy.spatial import HalfspaceIntersection
import cvxpy as cp
from functools import lru_cache
E=np.eye(4)
pairs=list(itertools.combinations(range(4),2))
F=np.eye(6)[:3]+np.eye(6)[::-1][:3]
def vertices(g):
 b=np.r_[g[:4],g[5:8]]
 v=np.vstack([E,E[0]+E[1:]])
 w=v[:,:3]-v[:,3:]
 p=HalfspaceIntersection(np.vstack([np.c_[w,-b],np.c_[-w,-b]]),np.zeros(3)).intersections
 return np.unique(np.c_[p,-p.sum(axis=1)].round(5),axis=0)
def prep(g):
 def pay(d):
  f=np.zeros(6)
  i=np.where(d>0)[0];j=np.where(d<0)[0]
  if not len(i):return f,f,0
  def ix(i,j):return pairs.index(tuple(sorted([i,j])))
  if min(len(i),len(j))==1:
   for t in i:
    for s in j:f[ix(t,s)]=min(d[t],-d[s])
   return f,f,0
  a,b=i;c,e=j
  def opt(t):
   h=np.zeros(6)
   h[ix(a,c)]=t;h[ix(a,e)]=d[a]-t;h[ix(b,c)]=-d[c]-t;h[ix(b,e)]=d[b]+d[c]+t
   return h
  return opt(min(d[a],-d[c])),opt(max(0,d[a]+d[e])),1
 V=vertices(g)
 Z=[]
 for i,w in enumerate(V):
  for t in V[i:]:
   z=w+t
   x,y,h=pay((w-t).round(6))
   Z.append(np.r_[z,x,y])
 return np.unique(np.asarray(Z).round(6),axis=0)
def branch(Z,perm):
 x,y=Z[:,4:10],Z[:,10:]
 order=F[list(perm)].T@np.arange(3)
 r=(((x-y)@order>0)[:,None])
 return Z[:,:3],np.where(r,y,x)
def solve(g,perm,st=1):
 V=prep(g)
 C,R=branch(V,perm)
 X=cp.Variable((3,2))
 r=cp.Variable(6)
 eq=[cp.norm(A[:,:3]@X,axis=1)<=r,(np.diff(F[list(perm)],axis=0)@r)>=0,cp.norm(C@X,axis=1)+R@r<=2]
 # objective
 J=np.array([[1,1,-1],[1,-1,1],[1,-1,-1]])/2
 return X,r,J,eq,C,R
def test(g,ang=8,st=1):
 a=np.cos(ang*np.pi/30);k=np.sin(ang*np.pi/30);m=1.618034+2*a
 obj=np.array([[a,k],[1.618034+a,-k],[-a,k]])
 q=np.array([-1,2*k])/(3-2*a)*1.0005
 out=[]
 for perm in itertools.permutations(range(3)):
  X,r,J,eq,C,R=solve(g,perm)
  for i in range(1+int(g[0]==2 and g[1]<2.7 and st==1)):
   for j in range(1+int(g[2]==2 and g[3]<2.7 and st==1)):
    L=(X[0]-X[1])@q if i else r[0];H=X[2]@(q*np.array([-1,1])) if j else r[-1]
    if st==2:L=r[1];H=r[4]
    rule=[2*(J[0]@X[:,0])<=L+H] if st==1 else [2*(J[1]@X[:,1])<=L+H] if st==2 else []
    p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(obj,X))),eq+rule)
    p.solve(solver='CLARABEL')
    out.append((p.value,perm,i,j,X.value,r.value))
 return max(out,key=lambda u:u[0])
if __name__=='__main__':
 for g in [gap(t=2.753,a=2.618),gap(t=2.753,d=2.753),gap(a=2.618,d=2.753),gap(a=2.618,e=2.753),gap(d=2.753,e=2.753)]:
  print(g,len(prep(g)))
  for ang,st in [(8,1),(10,0),(15,2 if g[6]==2 else 0)]:
   a=test(g,ang,st);print(ang,a[:4],np.round(a[4],4).ravel(),flush=True)

