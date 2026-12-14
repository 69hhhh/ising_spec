"""Exact clipped Virasoro blocks for the joint charge Gram matrix."""
from ratio_charge import cl, check
import virasoro
from flint import fmpz_mat,fmpq,fmpq_mat
from math import factorial
from functools import cache
from pathlib import Path
import json,time,sys
def currents():
 d=json.loads(Path('../ising_spec/ising_currents_certificate.json').read_text())['certificates']
 return {int(k):[(int(t),tuple(w)) for t,w in v['J']] for k,v in d.items() if k!='1'}
js=currents()
@cache
def x(n):
 return cl.states('NS',n)
@cache
def idx(n):
 return {v:i for i,v in enumerate(x(n))}
@cache
def moves(n,k):
 if k<0:return [(i,j,t) for j,i,t in moves(n+k,-k)]
 if not k:return [(i,i,4*n) for i in range(len(x(n)))]
 ii=idx(n+k)
 return [(j,ii[w],t) for j,v in enumerate(x(n)) for w,t in cl.move('NS',k,v)]
def L(n,k,v):
 a=[0]*len(x(n+k))
 for j,i,t in moves(n,k):
  a[i]+=t*v[j]
 return a
def climb(n,m,v):
 for j in range(n,m):v=L(j,1,v)
 return v
def add(z,a,v):
 if a:
  for i,t in enumerate(v):z[i]+=a*t
def J(s):
 z=[0]*len(x(s+1))
 for t,w in js[s]:
  v=cl.vir('NS',w)
  add(z,t*4**(s+1-len(w)),[v.get(e,0) for e in x(s+1)])
 return z
def simple(s):
 z=[0]*len(x(s+2));v=J(s)
 for k in range(-1,s+2):
  add(z,(-1)**(k+1)*(factorial(s+2)//factorial(k+1))*4**(s+1-k),
       climb(s+1-k,s+2,L(s+1,-k,v)))
 return z,4**(s+1+s+3)*2**s*factorial(s+2)
def rising(h,r):
 a=1
 for i in range(r):a*=h-i
 return a
def block(n,m,w,v):
 # all m' <= m. 4^#2 times Y(w,1).
 r=w.index(2);h=sum(w);w=w[r+1:]
 if not w:return [([rising(j-n-2,r)*i for i in L(n,j-n,v)] if r else L(n,j-n,v)) for j in range(m+1)]
 z=[[0]*len(x(j)) for j in range(m+1)]
 if m>=2:
  sub=block(n,m-2,w,v)
  for j in range(m-1):
   for k in range(2,m-j+1):
    add(z[j+k],1,L(j,k,sub[j]))
 for k in range(-1,n+1):
  u=L(n,-k,v)
  if not any(u):continue
  sub=block(n-k,m,w,u)
  for j in range(m+1):add(z[j],1,sub[j])
 if r:
  for j in range(m+1):
   a=rising(j-n-h+r,r)
   z[j]=[a*b for b in z[j]]
 return z
def resid(s,n,v):
 m=n+s
 z=[0]*len(x(m))
 for t,w in js[s]:
  check(w[0]==2)
  a=-t*4**(s+1-w.count(2))
  w=w[1:]
  sub=block(n,m-2,w,v)
  for k in range(2,m+1):
   add(z,a,L(m-k,k,sub[m-k]))
  for k in range(-1,n+1):
   u=L(n,-k,v)
   if any(u):add(z,a,block(n-k,m,w,u)[-1])
 return z,4**(s+1)*2**s
def wordsat(mx,mn=0):
 yield ()
 for s in js:
  if mn<=s<=mx:
   for z in wordsat(mx-s,s):
    yield (s,)+z
@cache
def vec(w):
 if not w:return L(0,2,[1]),4
 if len(w)==1:return simple(w[0])
 v,d=vec(w[1:]);t,e=resid(w[0],2+sum(w[1:]),v)
 return t,e*d
def calc(n,verbose=True):
 start=time.time();words=list(wordsat(n-2));W=[];den=[]
 for w in words:
  t,d=vec(w);m=2+sum(w)
  W.append(climb(m,n,t));den.append(d*4**(n-m))
  if verbose:print('word',w,round(time.time()-start,2),flush=True)
 b=len(words);g=fmpz_mat(b,b)
 for r in range(n+1):
  if len(x(n-r)):
   M=fmpz_mat(W);k=(factorial(n)//factorial(r))*4**(n-r)
   g+=M*M.transpose()*(k*k)
  if r<n:W=[L(n-r,-1,u) for u in W]
 ref=fmpq(g[0,0],den[0]**2)
 G=fmpq_mat([[fmpq(g[i,j],den[i]*den[j])/ref for j in range(b)] for i in range(b)])
 check(G[0,1]==fmpq(15773,23040))
 check(G[1,1]==fmpq(25107941039,50606899200))
 print('Gram dimension',n,b,len(x(n)),round(time.time()-start,3),flush=True)
 return words,G
if __name__=='__main__':
 n=40
 w,g=calc(n)
 Path("tmp/fusion_gram.json").write_text(json.dumps({"words":w,"g":[[str(x) for x in v] for v in g.tolist()]}))
