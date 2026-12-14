"""One chirality and both momenta for four A and two B. Exact in Q(sqrt(5))."""
from bg_five import power, t,u,v,w,check,sp,chi,combinations,permutations
from sympy import groebner,Poly,factor,sqrt
b=(1+sqrt(5))/2
d=1-b
def sig(j):return b if j%5 in [1,4] else d
def FS(i,j):
 if i==1:return sp.expand(power(4)[j]-sig(j))
 return sp.expand(power(3)[j]-sp.expand(sig(j)*(-d)**j)*power(2)[j].subs({t:1,u:w}))
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
def gd(i):
 F=[sp.expand(FS(i,j).subs(t,b if i==1 else 1)) for j in [7,11,13,17,19]]
 g=groebner(F,v,w,u,extension=sqrt(5),order='grevlex')
 print('init',i,len(g),flush=True)
 if i==1:check(g.reduce((w*(v-b*w)).expand())[1]==0)
 return g
def mon(g,i,h,D):
 # All polynomials of degree at most D whose products with h lie in g.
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
 check(all(not (prod*R.from_expr(q)).rem(basis) for q in H))
 return H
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
 for j in chi[:4]:
  row=data(j)
  for a,c in combinations(rows,2):
   M=a[0]*(c[1]*row[2]-c[2]*row[1])-a[1]*(c[0]*row[2]-c[2]*row[0])+a[2]*(c[0]*row[1]-c[1]*row[0])
   g=g.gcd(M)
  rows.append(row)
 check(g.monic()==X**3)
 print('line',i,'gcd = parameter cubed',flush=True)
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

   for T in combinations(rows,3):
    D=dt([*T,row])
    if not D:continue
    gs.append(D.as_expr())
    g1=groebner([l.as_expr() for l in basis]+gs,v,w,u,extension=sqrt(5),order='grevlex')
    print(j,len(gs),len(g1),[l.LM(order='grevlex').exponents for l in g1.polys],flush=True)
    if g1[0]==1:break
   rows.append(row)
   if gs and g1[0]==1:break
  check(gs and g1[0]==1 and j==(17 if i==1 else 19))
def rk4():
 a=sp.Symbol('a')
 h=1/b
 f=[]
 for p,q in [(b-1,2*b-3),(a,(2-b)*a)]:
  mat=[]
  for j in chi:
   mat.append([sp.expand(sp.diff(power(3)[j],m).subs({t:1,u:p,v:q})/j) for m in [t,u,v]])
  f.append(mat)
 for p,q in [(1,1+b),(2-b,1),((3-b)/5,(2+b)/5)]:
  mat=[]
  for j in chi:
   x=power(2)[j].subs({t:1,u:w})-sp.expand(sig(j)*(-d)**j)*power(2)[j]
   mat.append([sp.expand(sp.diff(x,m).subs({t:1,w:p,u:q})/j) for m in [w,u,t]])
  f.append(mat)
 for i,mat in enumerate(f):
  print('case',i,flush=True)
  def nz(M):
   ans=sp.expand(M.det())
   return bool(sp.rem(ans,a**2-a+2-b,a,extension=sqrt(5)))
  for r0 in [0,3]:
   ans=sp.rem(sp.expand(sp.Matrix(mat[r0:r0+3]).det()),a**2-a+2-b,a,extension=sqrt(5))
   check(sp.gcd(ans,a**2-a+2-b,a,extension=sqrt(5))==1)
  if i<=1:
   p,q=[(b-1,2*b-3),(a,(2-b)*a)][i]
   det1=sp.rem(sp.expand(sp.Matrix([[1,0,0],mat[1],mat[2]]).det()),a**2-a+2-b,a,extension=sqrt(5))
   if i==0:
    check(det1==0 and sp.simplify(sp.Matrix([[0,q,-p],mat[1],mat[2]]).det())!=0)
   else:check(sp.gcd(det1,a**2-a+2-b,a,extension=sqrt(5))==1)
 check(sp.expand(sig(19)**3-sig(17)**2*sig(23))!=0)
 print('four PASS',flush=True)
def rk3(extended=False):
 a,x,H,Z,W=sp.symbols('a x H Z W')
 for M,scale in [(b,1),(d,b*b)]:
  S0,S1=1,1;S={}
  for j in range(1,6):
   S0,S1=S1,sp.expand(x*S1-v*S0)
   if j>=3:S[j]=sp.expand(S1+(M-1)**2 if j==3 else S1-1)
  F=sp.expand(sp.resultant(S[3],S[5],v))
  L=sp.rem(S[5],S[3],v).expand()
  P,Q=L.coeff(v),L.subs(v,0)
  print('first',sp.degree(F,x),sp.gcd(P,F,x,extension=sqrt(5)))
  A=sp.expand(sp.resultant((M+Z)*(M*H+Z)*scale-W*H,Z*Z-x-2*H,Z))
  T=sp.expand(sp.resultant(A,H**2-v,H))
  print('A',sp.degree(T,v))
  R=sp.expand(sp.resultant(T,L,v,x,W,extension=sqrt(5)))
  f=sp.expand(sp.resultant(F,R,x,W,extension=sqrt(5)))
  print(sp.degree(f,W))
  g=sp.Poly(f,W,extension=sqrt(5))
  K=g.domain
  def cert(lo,hi,dep):
   vals=g.rep.to_list()
   a=[K.zero]*33
   from math import comb
   for i,c in enumerate(vals):
    for k in range(33-i):a[k]+=c*K.convert(comb(32-i,k)*lo**(32-i-k)*(hi-lo)**k)
   coeff=[sum((a[k]*K.convert(comb(32-k,l-k)) for k in range(l+1)),K.zero) for l in range(33)]
   def sign(h):
    v=K.to_sympy(h)
    A,B=v.as_coeff_Add()
    B=(B/sqrt(5)).expand()
    return sp.sign(A if A*A>5*B*B else B)
   if len(set(map(sign,coeff)))==1 and coeff[0]!=K.zero:return dep
   check(dep<10)
   mid=(lo+hi)/2
   return max(cert(lo,mid,dep+1),cert(mid,hi,dep+1))
  upper=1036 if extended else 806
  depth=cert(sp.Rational(584,100),sp.Rational(upper,100),0)
  check(g.degree()==32 and depth<=(2 if extended else 0))
  print("W upper",upper,"depth",depth,flush=True)
  print('mixed triple PASS',flush=True)
if __name__=='__main__':
 rk4()
 rk3()
 for i in (1,2,3):lin(i)
 for i in (1,2):rk(i,gd(i))
 print("PASS")



