import numpy as np,sys
sys.path.insert(0,'.')
import fusion as fu
z=np.exp(1j*np.pi/32)
def num(v):
    if v==0:return 0
    return sum(float(x)*z**(2*i) for i,x in enumerate(reversed(v.to_list())))
class Q(fu.Q):
    def shift(self,n):
        r=Q(self.dims)
        for (k,s,t),a in self.ar.items():
            r.ar[k,s,t]=np.array(a,dtype=complex)*z**(n*(-1)**k)
        return r
def conv(x):
    r=Q(x.dims)
    for k,a in x.ar.items():r.ar[k]=np.array([[num(t) for t in row] for row in a],complex)
    return r
X,Y=map(conv,[fu.X,fu.Y])
for name in ('F','R'):
    h=getattr(fu,name)
    setattr(fu,name,lambda *args,h=h:num(h(*args)))
fu.o=0
fu.Q=Q
def show(v):
    A,B=[np.array(v.ar[0,k,1]) @ np.array(v.ar[0,1,k]) if v.dims[k] else np.zeros((v.dims[1],)*2) for k in [0,2]]
    print(v.dims,*[np.round(np.sort(np.linalg.eigvals(M).real),6) for M in [A,B,A+B]],sep='\n')

import scipy.linalg as sl
def a(X,s,t):
    return np.array(X.ar[0,s,t]).reshape((X.dims[t],X.dims[s]))
def hom(x,y,adj=False):
    idx=[(s,i,j) for s in range(3) for i in range(y.dims[s]) for j in range(x.dims[s])]
    rows=[]
    for s,t in [(1,0),(1,2),(0,1),(2,1)]:
        A=a(x,s,t)
        B=a(y,t,s).conj().T if adj else a(y,s,t)
        for i in range(y.dims[t]):
            for j in range(x.dims[s]):
                rows.append([A[b,j] if r==t and i==q else -B[i,q] if r==s and j==b else 0
                           for r,q,b in idx])
    N=sl.null_space(np.array(rows,dtype=np.complex128),rcond=1e-8)
    if N.shape[1]!=1:return N.shape[1]
    h=[np.zeros((y.dims[s],x.dims[s]),complex) for s in range(3)]
    for (s,i,j),v in zip(idx,N[:,0]):h[s][i,j]=v
    return h
def minor(x,y):
    h=hom(x,y)
    if isinstance(h,int):
        print('mono fail',h)
        h=hom(y,x)
        if isinstance(h,int):
            print('epi fail',h)
            return None
        E=[sl.null_space(M) for M in h]
    else:E=[sl.null_space(M.conj().T) for M in h]
    q=Q([M.shape[1] for M in E])
    for s,t in [(1,0),(1,2),(0,1),(2,1)]:
        q.ar[0,s,t]=E[t].conj().T @ a(y,s,t) @ E[s]
    return q
def positive(x):
    g=hom(x,x,True)
    print('reality',x.dims,end=' ')
    if isinstance(g,int):
        print('fail',g)
        return
    for a0 in g:
        if a0.shape[0]:
            print(np.round(np.linalg.eigvalsh(a0/g[0][0,0]),6),end=' ')
    print()
O=Q([1,0,0])
for p in (X,Y.shift(16)):
    m,n=O,p
    for i in range(2,6 if p is X else 4):
        t=p.shift(i-1)*n.shift(-1)
        m,n=n,minor(m.shift(-2),t)
        if n is None:break
        positive(n)
p=minor(X.shift(9),Y.shift(19)*X.shift(-37))
if p:positive(p)
