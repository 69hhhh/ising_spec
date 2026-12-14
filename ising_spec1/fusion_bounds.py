"""Rigorous ellipsoid and Taylor checks for the three mixed mass windows.
First run fusion_gram.py. Only python-flint ball bounds decide comparisons.
"""
import virasoro
from flint import arb as A, arb_mat as Mat, arb_series as Ser, fmpq, ctx
from pathlib import Path
from math import prod
import json
ctx.prec=512
def check(b):
 if not b:raise ArithmeticError("inconclusive ball comparison")
def rng(a,b):return A(a).union(A(b))
def mag(x):return x.abs_upper()
def show(x):return x.str(10)
def unit(n,i):return [int(i==j) for j in range(n)]
def top(X):return max(mag(x) for x in X)
def matabs(X):return Mat([[mag(x) for x in row] for row in X.tolist()])
def col(M,k=0):return Mat([[z[k]] for z in M.tolist()])
def maxrows(X):return top([sum(mag(x) for x in row) for row in X.tolist()])
spins=(7,11,13,17,19,23,29)
p=A('.929895');q=A('.0207')
tmax=A('.0000021')
pi=A.pi();phi=(1+A(5).sqrt())/2;vstar=2*(pi/30).cos()
N=24
ctx.cap=N+1
def matrix():
 global G,w,n,c,d,e
 raw=json.loads(Path('tmp/fusion_gram.json').read_text())
 w=[tuple(z) for z in raw["words"]];n=len(w)
 check(n==49 and w[0]==() and w[1]==(7,) and max(map(sum,w))==38)
 M=Mat([[A(fmpq(x)) for x in row] for row in raw['g']])
 scales={s:M[0,w.index((s,))]/A('.944') for s in spins}
 scales[7]=A('.72478146')
 h=[prod(scales[s] for s in z) for z in w]
 G=Mat([[M[i,j]/(h[i]*h[j]) for j in range(n)] for i in range(n)])
 check(G[0,0].contains(1))
 ix=[i for i in range(n) if w[i] and w[i][0]==7]
 C=Mat([unit(n,0)]+[[int(j==i)-int(j==w.index(w[i][1:])) for j in range(n)] for i in ix])
 L=Mat([[0]*n]+[unit(n,w.index(w[i][1:])) for i in ix])
 check(C.nrows()==28)
 V=G*C.transpose()*(C*G*C.transpose()).inv()
 R=G-V*C*G
 H=V*L
 c=col(V);d=H*c
 D=Mat([[(mag(R[i,i])*(1/p-1)).sqrt()] for i in range(n)])
 check(tmax*scales[7]>A('.00000148') and maxrows(H)<408)
 b=D+tmax**2*matabs(H*d)
 z=top(b.entries())/(1-tmax*maxrows(H))
 e=b+matabs(H)*Mat([[tmax*z]]*n)
 print("Gram size",n,"constraints",C.nrows(),"||H||_inf",show(maxrows(H)),flush=True)
 check(top(e.entries())<A('6.71e-11'))
 print("max errors",show(top(D.entries())),show(top(e.entries())),flush=True)
 for s in spins:
  i=w.index((s,))
  print("A normalized",s,show(c[i,0]),show(d[i,0]),show(e[i,0]),flush=True)
  check(c[i,0]-tmax*mag(d[i,0])-e[i,0]>A('.9989'))
def second():
 ix=[i for i in range(n) if w[i] and w[i][0]==7]
 L=Mat([[0]*n]+[unit(n,w.index(w[i][1:])) for i in ix])
 r=-A('.01542786')/A('.72478146')
 C=Mat([unit(n,0)]+[unit(n,i) for i in ix])-r*L
 V=G*C.transpose()*(C*G*C.transpose()).inv()
 R=G-V*C*G
 H=V*L
 center=col(V);der=H*center
 t=A('1.11e-6')
 check(t*A('.72478146')>A('.00000080'))
 U=H*R*H.transpose();M=H*H;Z=M*G*M.transpose()
 for s in spins:
  j=w.index((s,))
  left=c[j,0]+rng(-tmax,tmax)*d[j,0]+rng(-e[j,0],e[j,0])
  err=((mag(R[j,j])/q).sqrt()+t*(mag(U[j,j])/q).sqrt()+t*t*(mag(Z[j,j])/q).sqrt())
  right=center[j,0]+rng(-t,t)*der[j,0]+rng(-err,err)
  ratio=right/left
  ref=2*(s*pi/5).cos()/phi**s
  print("unconditional normalized ratio",s,show(ratio),"rel err",show(mag(ratio/ref-1)))
  check(abs(ratio/ref-1)<A('.0024'))
def func(kind,s,t):
 if kind=='A':return 2*(s*(t/2).acos()).cos()/t**s
 if kind=='B':return 1/(2*(s*(1/(2*t)).acos()).cos()*t**s)
 if kind=='C':return (s*t).sin()/t.sin()**s
 if kind=='D':return t.sin()**s/(s*t).sin()
 raise ValueError(kind)
def quot(kind,t):
 d0={s:func(kind,s,t) for s in spins}
 return [prod((d0[s] for s in word),start=Ser([1])) for word in w]
def cols(M):return Mat([x.entries() for x in M]).transpose()
def row(M,i):return Mat([M.tolist()[i]])
def data(kind,angles):
 if kind!='C':
  xx=quot(kind,Ser([phi,1]))
  z0=Mat([[z[0]] for z in xx]);z1=Mat([[z[1]] for z in xx])
  J=[z1,z0]
 else:
  xx=quot('C',Ser([angles[0],1]));yy=quot('D',Ser([angles[1],1]))
  J=[Mat([[x[a]*y[b]] for x,y in zip(xx,yy)]) for a,b in [(1,0),(0,1),(0,0)]]
 M=Mat([[J[j][i,0]*c[i,0] for j in range(len(J))] for i in range(n)])
 Z=G.solve(M)
 B=(M.transpose()*Z).inv()*Z.transpose()
 lam=Mat(B.tolist()[:-1])
 cov=B*G*B.transpose()
 sig=[(cov[i,i]*(1/q)).sqrt() for i in range(lam.nrows())]
 print("test",kind,[show(x) for x in sig],"largest coefficient",show(top(lam.entries())),flush=True)
 # Last row tests the component along the nominal B vector.
 return B,cov,sig
def polys(kind,t,angles):
 if kind in 'AB':return [Ser([1])]+quot(kind,t)
 if kind=='C':
  u=t.sin()/(angles[0]).sin()
  b={s:(s*t).sin()/(angles[0]).sin()**s for s in spins}
  return [u**38]+[u**(38-sum(z))*prod((b[s] for s in z),start=Ser([1])) for z in w]
 if kind=='D':
  m={s:38//s for s in spins}
  u=t.sin()
  h={s:(s*t).sin()/(s*angles[1]).sin() for s in spins}
  den=prod((h[s]**m[s] for s in spins),start=Ser([1]))
  return [den]+[u**sum(z)*prod((h[s]**(m[s]-z.count(s))/(s*angles[1]).sin()**z.count(s) for s in spins),start=Ser([1])) for z in w]
 raise ValueError()
def coefs(kind,r,angles):
 if kind=='-':return Mat([[1]]*(n+1))
 a0={'A':phi,'B':phi,'C':angles[0],'D':angles[1]}[kind]
 exact=polys(kind,Ser([a0,1]),angles)
 rem=polys(kind,Ser([a0+rng(-r,r),1]),angles)
 check(all(z.prec>=N+1 for z in exact+rem))
 return Mat([[x[j] for j in range(N)]+[y[N]] for x,y in zip(exact,rem)])
def hor1(P,x):
 z=P[-1]
 for b in reversed(P[:-1]):z=b+x*z
 return z
def hor2(P,x,y):
 return hor1([hor1(z,y) for z in P],x)
def evalcol(P,x):return [hor1(r,x) for r in P]
def tmat(P,Q,u):return (P.transpose()*Mat([[v*r for r in z] for v,z in zip(u,Q.tolist())])).tolist()
def cert(kind,rx,ry,angles=(3*pi/10,pi/6)):
 B,cov,sig=data(kind,angles);k=B.nrows()-1
 J=coefs(kind,rx,angles);K=coefs('D' if kind=='C' else '-',ry,angles)
 a,b=J.tolist(),K.tolist()
 P=Mat(a[1:]);Q=Mat(b[1:])
 W=[]
 for j in range(k+1):
  v=B.tolist()[j]
  t=tmat(P,Q,[v[i]*c[i,0] for i in range(n)])
  if j<k:
   h,l=[(1,0),(0,1)][j];t[h][l]-=1
  s=tmat(P,Q,[v[i]*d[i,0] for i in range(n)])
  er=[mag(v[i])*e[i,0] for i in range(n)]
  W.append((t,s,er))
 def evals(x,y,allrows=False):
  den=hor1(a[0],x)*hor1(b[0],y)
  err=[mag(z)*mag(r) for z,r in zip(evalcol(a[1:],x),evalcol(b[1:],y))]
  terms=[]
  for j,(t,s,er) in enumerate(W):
   r=hor2(t,x,y)
   g=mag(hor2(s,x,y))*tmax+sum(ee*rr for ee,rr in zip(err,er))
   terms.append(r+rng(-g,g))
  answers=[]
  for j in range(k):
   val=terms[j]
   if allrows:
    check(den>0 and cov[k,k]>0)
    v=cov[j,k]/cov[k,k]
    c0=terms[k]/den
    eps=(cov[j,j]-cov[j,k]**2/cov[k,k])*(1/q-c0**2/cov[k,k])
    bound=mag(den)*mag(eps).sqrt()
    val-=v*terms[k]
   else:bound=mag(den)*sig[j]
   answers.append(-val+rng(-bound,bound))
  return answers,den,terms
 return evals
def initial():
 check((A('.9716')*A('.99781').sqrt()-A('.133')*A('.00219').sqrt()-A('.1962')*A('1.04e-11').sqrt()-A('1e-8'))**2>p)
 check(abs(rng('1.618029','1.618039')-phi)<A('6e-6'))
 check(abs(rng('1.618023','1.618046')-phi)<A('13e-6'))
 l,r,j,h=map(A,('1.6083','1.6213','1.9778','1.993'))
 check(j>r and j**2>r**2+1)
 for u in (l,r):
  for v in (j,h):
   check(abs(((1+v**2-u**2)/(2*v)).acos()-3*pi/10)<A('.014'))
   check(abs(((u**2+v**2-1)/(2*u*v)).acos()-pi/6)<A('.005'))
 for s in spins:
  check(mag(1/(s*(pi/6+rng('-.005','.005'))).sin())<4)
  check(mag(1/(s*(1/(2*rng('1.618023','1.618046'))).acos()).cos())<4)
 for y in ('-.005','.005'):
  check(-func('C',7,3*pi/10-A('.0003'))*func('D',7,pi/6+A(y))<A('.02123'))
 check(-func('C',7,3*pi/10+A('.0003'))*func('D',7,pi/6)>A('.02139'))
 print('Initial angle, mass and sign checks passed.')
def witness():
 values=list(map(A,['0.999999998010984224848424106748128948720534',
 '0.998969035541997822028545455388592342661513',
 '0.999513342130965400587458452487896009293163',
 '0.999654370926573542852048416194222809602677',
 '0.999693674919615526318254513144752689222464',
 '0.999770482395384529661174888460573365170712',
 '0.999825989195067595533087223230303570597734']))
 s0=dict(zip(spins,values))
 u=phi+A('1e-10')
 r={s:func('A',s,u) for s in spins}
 a0=s0[7]*A('.72478146');b0=a0*r[7]
 check(abs(a0-A('.72478146'))<A('.00000148') and abs(b0+A('.01542786'))<A('.00000080'))
 check(A('.0212850')<-r[7]<A('.02128745'))
 v=2*((u/2).acos()-pi/6).cos()
 check(A('1.9778')<v<A('1.993') and abs(v-vstar)<A('2.08e-9'))
 Y=Mat([[prod(s0[s] for s in z),prod(s0[s]*r[s] for s in z)] for z in w])
 S=Mat([[1/A('.930'),0],[0,1/A('.021')]])-Y.transpose()*G.solve(Y)
 check(S[0,0]>A('.015') and S.det()>A('.32'))
 print('A+C nearby feasible point',show(S[0,0]),show(S.det()))
def verify():
 initial()
 matrix()
 second()
 witness()
 trials=[('A','6e-6','0','1.03e-8'),('B','13e-6','0','3.90e-10'),('C','.0003','.005','1.05e-8')]
 for kind,x0,y0,goal in trials:
  rx,ry=A(x0),A(y0)
  z=cert(kind,rx,ry)
  for k in range(9):
   a,b,_=z(rng(-rx,rx),rng(-ry,ry),k>=7)
   if mag(a[0])<rx:rx=mag(a[0])
   if kind=='C' and mag(a[1])<ry:ry=mag(a[1])
   if k in (0,1,2,3,4,6,7,8):print(kind,k+1,show(rx),show(ry),flush=True)
  du=rx
  if kind=='C':
   al=3*pi/10+rng(-rx,rx);be=pi/6+rng(-ry,ry)
   du=mag(al.sin()/be.sin()-phi)
   dv=mag((al+be).sin()/be.sin()-vstar)
   check(rx<A('8.70e-9') and ry<A('6.30e-11') and dv<A('2.08e-9'))
   print('C mass deviation',show(dv))
  check(du<A(goal))
  print(kind,'conditional u deviation',show(du),'<',goal)
 print('Checks passed. These estimates do not imply the presence of any pole.')
if __name__=='__main__':verify()


