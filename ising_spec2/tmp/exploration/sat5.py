from leads import *
def sat(i):
 F=[sp.expand(FS(i,j).subs(t,b if i==1 else 1)) for j in [7,11,13,17,19]]
 for it in range(6):
  g=groebner(F,v,w,u,extension=sqrt(5),order='grevlex')
  print('init',i,it,len(g),flush=True)
  F=[]
  for h in g.polys:
   a=h.as_expr()
   for q in ([w] if i==1 else [w,v]):
    while a.subs(q,0)==0:a=sp.cancel(a/q).expand()
   F.append(a)
   print(' ',h.total_degree(),a if len(str(a))<310 else len(str(a)),flush=True)
  if F==[q.as_expr() for q in g.polys]:break
 return g
if __name__=='__main__':sat(1);sat(2)
