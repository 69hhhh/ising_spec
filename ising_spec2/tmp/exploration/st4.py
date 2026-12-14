from sat5d import *
def test():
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
  print('depth',cert(sp.Rational(584,100),sp.Rational(806,100),0))
if __name__=='__main__':test()
