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
  h=sp.Poly((f*f.xreplace({sqrt(5):-sqrt(5)})).expand(),W,domain=sp.QQ)
  print(h.degree(),h.count_roots(sp.Rational(584,100),sp.Rational(806,100)),flush=True)
if __name__=='__main__':test()


