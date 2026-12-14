from sat5 import *
from sympy.polys.matrices import DomainMatrix
def gd(i):
 F=[sp.expand(FS(i,j).subs(t,b if i==1 else 1)) for j in [7,11,13,17,19]]
 g=groebner(F,v,w,u,extension=sqrt(5),order='grevlex')
 print('init',i,len(g),flush=True)
 return g
def mon(g,i,h,D):
 # all products xyz * f
 from sympy.polys.rings import ring
 R,V,W,U=ring('v,w,u',g.domain,order='grevlex')
 basis=[R.from_dict(a.rep.to_dict()) for a in g.polys]
 prod=R.from_expr(h)
 polys=[V**j*W**k*U**(d-j-k) for d in range(D+1) for j in range(d+1) for k in range(d+1-j)]
 qs=[(prod*p).rem(basis) for p in polys]
 labels=list(set(e for p in qs for e in p))
 arr=DomainMatrix.from_list_flat([p.get(e,g.domain.zero) for p in qs for e in labels],(len(qs),len(labels)),g.domain)
 print(arr.shape,flush=True)
 K=arr.transpose().nullspace(divide_last=True)
 print(K.shape,flush=True)
 H=[sum((vals[k]*g.domain.to_sympy(a) for k,a in enumerate(q) if a),sp.S.Zero).expand() for q in K.to_list() for vals in [[p.as_expr().subs({'v':v,'w':w,'u':u}) for p in polys]]]
 return H
if __name__=='__main__':
 i=2
 g=gd(i)
 for h in [v*w,v*w*(v-u),v*w*(w-b**2),v**2*w**2*(v-u)]:
  H=mon(g,i,h,3)
  for a in H[:5]:print(' ',factor(a,extension=sqrt(5)),flush=True)
