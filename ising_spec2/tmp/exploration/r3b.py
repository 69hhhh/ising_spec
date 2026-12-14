from sat5f import *
import numpy as np
a=sp.Symbol('a')
for B1 in [d,b]:
 B0=float(B1)
 Z,H=1,1;S={}
 for k in range(1,6):
  Z,H=H,sp.expand(a*H-v*Z)
  if k>=3:S[k]=sp.expand(H+(B1-1)**2 if k==3 else H-1)
 Q=sp.Poly(sp.expand(sp.resultant(S[3],S[5],v)),a)
 for x in np.roots(list(map(float,Q.all_coeffs()))):
  for y0 in np.roots(list(map(complex,sp.Poly(S[3].subs(a,x),v).all_coeffs()))):
   if abs(complex(S[5].subs({a:x,v:y0})))>1.e-5:continue
   a0,a1=np.sqrt(np.roots([1,-x,y0+0j]))
   vals=[(B0+i*a0+j*a1)*(B0+i/a0+j/a1)*(1 if B0>0 else 2.6180339887) for i in [-1,1] for j in [-1,1]]
   print(round(B0,3),np.round(x,3),np.round(vals,4))
