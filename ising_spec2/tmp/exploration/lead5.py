from bg_five import *
from sympy import groebner,Poly,factor,sqrt
b=(1+sqrt(5))/2
d=1-b
def sig(j):return b if j%5 in [1,4] else d
def run(i,J):
 F=[]
 for l in J:
    if i==1:x=power(4)[l].subs(t,b)-sig(l)
    elif i==2:x=power(3)[l].subs(t,1)-sig(l)*(-d)**l*power(2)[l].subs({t:1,u:w})
    F.append(sp.expand(x))
 print("start",i,J,flush=True)
 g=groebner(F,v,w,u,extension=sqrt(5),order='grevlex')
 print("got",len(g),flush=True)
 for x in g.polys:
    print(factor(x.as_expr(),extension=sqrt(5)),flush=True)
if __name__=='__main__':
 for i in [1,2]:
    run(i,[7,11,13,17])

