from sat5d import *
def zero(i,g):
 for j in ([w**3*(u-w-1)] if i==1 else [(v*w)**6*(v-u),(v*w)**6*(w-b**2)]):
  H=mon(g,i,j,4)
  a=groebner(H,v,w,u,extension=sqrt(5),order='grevlex')
  print('grev',len(a),a.is_zero_dimensional,flush=True)
  if a.is_zero_dimensional:
   for l in a.fglm('lex').polys:print(l.total_degree(),l.as_expr() if len(str(l.as_expr()))<150 else len(str(l.as_expr())),flush=True)
   print('uni',factor(l.as_expr(),extension=sqrt(5)),flush=True)
if __name__=='__main__':
 for i in [1,2]:zero(i,gd(i))
