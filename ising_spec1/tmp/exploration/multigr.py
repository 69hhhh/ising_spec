from shell_charge import *
from pathlib import Path
import json,time,sys
from functools import reduce
curr={int(k):[(S.Integer(t),tuple(w)) for t,w in d['J']] for k,d in json.loads(Path('../ising_spec/ising_currents_certificate.json').read_text())['certificates'].items() if k!='1'}
@cache
def vs(s):
  return sum((k*reduce(lambda y,j:y if not j else L(sum(w)-sum(w[:j]),-w[j-1])*y,range(len(w),0,-1),S.Matrix([1])) for k,w in curr[s]),S.zeros(len(x(s+1)),1))
def up(z,m,n):
  for j in range(m,n):z=L(j,-1)*z
  return z
@cache
def ds(s): # z at s+2
  # skew symmetry Res J(s+1) T = sum_{k=-1} (-1)^k/k! d^(k+1) L_k J
  z=vs(s);y=S.zeros(len(x(s+2)),1)
  for k in range(-1,s+2):
   y+=(-1)**(k+1)*up(L(s+1,k)*z,s+1-k,s+2)/factorial(k+1)
  return y/S.Integer(2)**s
@cache
def pt(t):
 if not t:return L(0,-2)*S.Matrix([1])
 if len(t)==1:return ds(t[0])
 n=2+sum(t[1:]);s=t[0]
 r=pt(t[1:])
 return -sum((k*(Y(n,n+s,w)*r) for k,w in curr[s]),S.zeros(len(x(n+s)),1))/S.Integer(2)**s
def wordsat(mx,mn=0):
 yield ()
 for s in curr:
  if mn<=s<=mx:
   for z in wordsat(mx-s,s):
    yield (s,)+z
def go(n=24,H=0):
 ts=time.time()
 words=list(wordsat(n-2));print(words,flush=True)
 w=S.Matrix.hstack(*[up(pt(v),2+sum(v),n) for v in words])
 print('making G',w.shape,time.time()-ts,flush=True)
 g=w.T*gram0(n)*w;g=g/g[0,0]
 check(g[0,1]==R(15773,23040))
 out={'words':words,'g':[[str(i) for i in v] for v in g.tolist()]}
 print('computed G',time.time()-ts,flush=True)
 Path('tmp/exploration/g'+str(n)+'.json').write_text(json.dumps(out))
 if H:
  h=matrices(n)[1]
  r=c(n).inv()*w
  h=r.T*h*r*R(24,factorial(2*n-1))
  check(h[0,0]==R(45,8))
  out['h']=[[str(i) for i in v] for v in h.tolist()]
  Path('tmp/exploration/g'+str(n)+'.json').write_text(json.dumps(out))
  print('computed H',time.time()-ts,flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))

