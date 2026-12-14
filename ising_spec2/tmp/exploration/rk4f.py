from sat5f import *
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
  for k in range(3,6): print(k,sp.Matrix(mat[:k]).rank() if not i==1 else 'x', [tuple(chi[n] for n in T) for T in combinations(range(k,7),3) if nz(sp.Matrix([mat[l] for l in T]))],flush=True)
def rk3():
 a=sp.Symbol('a')
 b0,c=1,1;S={}
 for k in range(1,9):
  b0,c=c,sp.expand(a*c-v*b0)
  if k>=3:S[k]=sp.expand(c-sig(2*k+1)*(-d))
 U=sp.S.Zero
 for k in [5,6,8]:
  T=sp.resultant(S[3],S[k],v)
  U=sp.gcd(U,T,a,extension=sqrt(5))
  print(k,factor(U,extension=sqrt(5)),flush=True)
if __name__=='__main__':rk3();rk4()
