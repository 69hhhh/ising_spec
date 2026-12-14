import numpy as np,itertools
from scipy.optimize import linprog
k=.743144825;B=1.618033989;m=2.9562952;c=2.6180339
E=np.eye(4)
def L(X,den=24):
 def gap(r):return (2.753 if set(r[:2]) in ({0,1},{2,3},{0,2},{1,3},{0,3},{1,2}) else 2)
 M=0;R=np.linalg.norm(X[:,None,:]-X[None,:,:],axis=2)
 ax=np.arange(den)*np.pi/den
 tx=np.stack([np.cos(ax),np.sin(ax)],1)@X.T
 for r in itertools.permutations(range(4)):
  # increasing order
  L=E[list(r[1:])]-E[list(r[:-1])]
  C=np.array([c if r[0]%2 else 2,gap(r),c if r[3]%2 else 2])@L
  for s in itertools.permutations(range(4)):
   J=E[list(s[1:])]-E[list(s[:-1])]
   D=np.array([c if s[0]%2 else 2,gap(s),c if s[3]%2 else 2])@J
   good=(tx@L.T>=-np.array([R[r[i],r[i+1]] for i in range(3)])).all(1)&(tx@J.T>=-np.array([R[s[i],s[i+1]] for i in range(3)])).all(1)
   good&=np.all(((E[list(r)]@E[list(s)].T).cumsum(axis=1).argmax(axis=1)[:,None] if False else np.ones((den,1))),1)
   for t in tx[good]:
    if any(t[i]>t[j]+1e-6 and r.index(i)<r.index(j) and s.index(i)<s.index(j) for i,j in itertools.permutations(range(4),2)): continue
    A=np.vstack([(E[:,None,:]-E[None,:,:]).reshape(-1,4),-L,J])
    b=np.r_[R.ravel(),L@t,J@t]
    sol=linprog((D-C)[:3],A[:,:3],b,bounds=(None,None))
    if sol.success and (v:=((C+D)@t-sol.fun)/2)>M:M=v;ans=(r,s,t,sol.x)
 return M,ans
def item(r,rr,S):
 X=np.array([(S+r)/2,(S-r)/2,(-S+rr)/2,(-S-rr)/2])
 obj=S[0]*m+(rr[0]-r[0])*B/2+(r[1]+rr[1])*k
 print(X,obj);q=L(X,10);print(q,obj/q[0])
if __name__=='__main__':
 item(np.array([-.558,.83]),np.array([.558,.83]),np.array([1.079,0]))



