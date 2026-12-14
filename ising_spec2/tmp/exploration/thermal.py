from math import *
w=2*pi; d=w-.7
def proof(P,Z,q):
   c=3.5+.01*P
   L=-log(Z)/(P*d)
   y=lambda E:c+.5*E
   u=lambda E,k:sqrt(.25+(y(E)/k)**2)
   v=lambda E:y(E)*2*u(E,q)/w
   h=lambda E:y(E)*2*u(E,q)*(u(E,q)+2*u(E,2*q))/w**2
   error=2000*P**2*Z**((2*w-3.1)/d)
   return [(f(L)+f(0))*Z**(w/d)*(1+Z**(w/d))+error for f in [v,h]]
for b,Y in [(1,6.8e-13),(1.55,2.15e-19)]:
 for j in range(4):
    P=b*2**j
    Z=(2.1*Y)**(2**j)/2.1
    for n in [1,2,3,4,5,6,7,8]:
      if j>0 and n not in [1,8]:continue
      print(P,n,*(format(x,'.4g') for x in proof(P,Z,n/b)))

