from bg_five import *
def tgt():
 Y=mul(X,[G,-E])
 V=[-prod(B,B),G]
 L=[G,-E]
 # two A have sum L product Y/V
 H=[]
 for j in [7,11,13,17,19,23,29]:
  P=[]
  for (a,b),f in sp.Poly(power(2)[j],t,u).terms():
   P=add(P,scale(mul(mul(pw(L,a),pw(Y,b)),pw(V,j//2-b)),int(f)*E))
  P=add(P,mul(pw(V,j//2),[-r(6,j)]+[O]*(j-1)+[coeff(2,j)]))
  H=gcd(H,P);print(j,len(H)-1)
 for n in range(60):
  q=prod(B,z(n))
  if value(H,q):continue
  print(n,[k for k in range(60) if (z(k)**2-(G-q)*z(k)+prod(value(Y,q),inv(value(V,q))))%mod==O])
  H=quotient(H,[-q,E])
 print(len(H))
if __name__=='__main__':tgt()
