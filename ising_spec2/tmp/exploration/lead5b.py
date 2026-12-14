from lead5 import *
def chk(i,J):
 F=[]
 for l in J:
    if i==1:x=power(4)[l].subs(t,b)-sig(l)
    elif i==2:x=power(3)[l].subs(t,1)-sig(l)*(-d)**l*power(2)[l].subs({t:1,u:w})
    F.append(sp.expand(x))
 m=sp.Symbol('m')
 print("start",i,J,flush=True)
 trim=[m*v*w-1] if i==2 else [m*w-1]
 g=groebner(F+trim,v,w,u,m,extension=sqrt(5),order='grevlex')
 print("got",len(g),flush=True)
 for x in g.polys:
    print(x.as_expr(),flush=True)
if __name__=='__main__':
 for i in [1,2]:
    chk(i,[7,11,13,17,19,23,29])

