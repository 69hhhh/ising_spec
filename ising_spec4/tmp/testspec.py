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
for f in [X.shift(1)*X.shift(-1),Y.shift(19)*X.shift(-37),Y.shift(15)*Y.shift(17),X.shift(-2)*X*X.shift(2)]:
    show(f)

