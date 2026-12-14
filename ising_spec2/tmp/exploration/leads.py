from lead5b import *
def FS(i,j):
 if i==1:return sp.expand(power(4)[j]-sig(j))
 return sp.expand(power(3)[j]-sp.expand(sig(j)*(-d)**j)*power(2)[j].subs({t:1,u:w}))
def gb(i):
 F=[]
 for j in [7,11,13,17,19]:
  F.append(sp.expand(FS(i,j).subs(t,b if i==1 else 1)))
 g=groebner(F,v,w,u,extension=sqrt(5),order='grevlex')
 print('init',len(g),flush=True)
 for j in [23,29]:
  f=sp.expand(FS(i,j).subs(t,b if i==1 else 1))
  q,h=g.reduce(f);print("reduce",j,len(str(h)),flush=True)
  if h:g=groebner([a.as_expr() for a in g.polys]+[h],v,w,u,extension=sqrt(5),order='grevlex')
 g=groebner([a.as_expr() for a in g.polys],v,w,u,extension=sqrt(5),order='lex')
 for a in g.polys:
  print("lex",a.as_expr() if len(str(a.as_expr()))<500 else len(str(a.as_expr())),flush=True)
if __name__=='__main__':gb(2)

