from sat5d import *
from sympy.polys.rings import ring
def lin(i):
 if i==1:vals={t:b,v:b*w,u:w+1};cols=[t,u,v];y=w
 if i==2:vals={t:1,v:u,w:b**2};cols=[t,v,w];y=u
 if i==3:vals={t:0,u:0,v:1,z0:0};cols=[t,u,z0];y=w
 R,X=ring(str(y),sp.QQ.algebraic_field(sqrt(5)))
 def data(j):
  f=FS(i,j) if i<3 else sp.expand(power(3)[j]+sp.expand(sig(j)*(-d)**j)*power(2)[j].subs({t:z0,u:w}))
  assert sp.expand(f.subs(vals))==0
  return [R.from_expr(sp.expand(sp.diff(f,q).subs(vals)/j)) for q in cols]
 rows=[];g=R.zero
 for j in chi:
  row=data(j)
  for a,c in combinations(rows,2):
   M=a[0]*(c[1]*row[2]-c[2]*row[1])-a[1]*(c[0]*row[2]-c[2]*row[0])+a[2]*(c[0]*row[1]-c[1]*row[0])
   g=g.gcd(M)
  rows.append(row)
  if g:print(i,j,factor(g.as_expr(),extension=sqrt(5)),flush=True)
z0=sp.Symbol('z0')
def rk(i,g):
 from itertools import permutations
 for h in ([w**3*(u-w-1)] if i==1 else [(v*w)**6*(v-u),(v*w)**6*(w-b**2)]):
  H=mon(g,i,h,4)
  a=groebner(H,v,w,u,extension=sqrt(5),order='grevlex')
  R,V,W,U=ring('v,w,u',g.domain,order='grevlex')
  basis=[R.from_dict(l.rep.to_dict()) for l in a.polys]
  print([l.LM for l in basis],flush=True)
  def norm(f):
   return R.from_expr(sp.expand(f.subs(t,b if i==1 else 1))).rem(basis)
  rows=[];gs=[]
  def dt(mat):
    ans=R.zero
    for p in permutations(range(4)):
      M=R.one
      for k,l in enumerate(p):M=(M*mat[k][l]).rem(basis)
      if sum(a>b for a,b in combinations(p,2))%2:ans-=M
      else:ans+=M
    return ans
  for j in chi:
   row=[norm(sp.diff(FS(i,j),q)) for q in [t,u,v,w]]
   print(j,flush=True)
   for T in combinations(rows,3):
    D=dt([*T,row])
    if not D:continue
    gs.append(D.as_expr())
    g1=groebner([l.as_expr() for l in basis]+gs,v,w,u,extension=sqrt(5),order='grevlex')
    print(j,len(gs),len(g1),[l.LM(order='grevlex').exponents for l in g1.polys],flush=True)
    if g1[0]==1:break
   rows.append(row)
   if gs and g1[0]==1:break
if __name__=='__main__':
 for i in [1,2,3]:lin(i)
 for i in [1,2]:rk(i,gd(i))
