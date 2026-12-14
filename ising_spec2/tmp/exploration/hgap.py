from shape4 import *
from scipy.spatial import HalfspaceIntersection
from itertools import product
def vertices(c):
 v=[[1,0,0],[0,1,0],[0,0,1]] +[[1,i,j] for i,j in product([-1,1],repeat=2)]
 b=np.array([c,2,2]+[4]*4)
 h=HalfspaceIntersection(np.c_[v+(-np.array(v)).tolist(),-np.tile(b,2)],np.zeros(3))
 return h.intersections
# s,t,u are group shifts coords. map A=(v1+v2)/2 and B=(v1-v2)/2
# dual of distance Lip requires minimum cost transport c_i to c_j, can compute as min over finitely many trees
def coeff(c):
 V=vertices(c)
 a=((V[:,None]+V[None,:])*.5).reshape(-1,3)
 b=((V[:,None]-V[None,:])*.5).reshape(-1,3)
 q=np.c_[np.ones(3),2*np.eye(3)-np.ones((3,3))]*.5
 b=b@q
 E=list(itertools.combinations(range(4),2))
 w=np.array([q[:,i]-q[:,j] for i,j in E])
 D=np.array([np.eye(4)[i]-np.eye(4)[j] for i,j in E])[:,:3]
 W=[]
 for t in itertools.combinations(range(6),3):
    S=np.eye(6)[list(t)]
    if abs(np.linalg.det(S@D))<.9:continue
    W.append(abs(b[:,:3]@np.linalg.inv(S@D)@S))
 return a,w,np.array(W)
def gap(x,k,a,w,W):
 x=x.reshape(3,2)
 h=max(nn(a@x)+np.min(W@nn(w@x),axis=0))
 return -np.sum(k*x)/h
if __name__=='__main__':
 for c in [2.618,2.999,3.2]:
    B=coeff(c)
    print(c,B[0].shape,flush=True)
    for k in [kk(1,v,5,3,1,v,5,3),kk(1,v,5,3,v,v,7,7)]:
      res=differential_evolution(gap,[(-1,1)]*6,args=(k,*B),popsize=8,maxiter=140)
      print(-res.fun,res.x,flush=True)
