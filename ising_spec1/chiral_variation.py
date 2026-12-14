# Exact Virasoro mass form comparison. See second_shell.tex.
import sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
from ratio_charge import cl,check
from math import factorial as f
import sympy as S
from functools import cache
R=S.Rational
def collect(rows,cols):
 return S.Matrix(len(rows),len(cols),[c.get(i,0) for i in rows for c in cols])
@cache
def x(n):
 return cl.states("NS",n)
@cache
def y(n):
 return cl.states("R",n)
@cache
def ww(n):
 return cl.bases("NS",n)[0][n]
@cache
def c(n):
 return collect(x(n),[cl.vir("NS",w) for w in ww(n)])
@cache
def b(n,r):
 return collect(y(r),[cl.B(w,r) for w in ww(n)])*S.diag(*[R(1,4**(len(w)+r)*f(r)) for w in ww(n)])
def move(name,m,k):
 return collect((x if name=='NS' else y)(m+k),[dict(cl.move(name,k,i)) for i in (x if name=='NS' else y)(m)])/4
def matrices(n):
 dn=len(x(n));r=n-1
 G=S.zeros(dn);mc=S.zeros(len(y(r)),dn)
 L=S.eye(dn)
 U=[None]*n;U[r]=S.eye(len(y(r)))
 for j in range(r-1,-1,-1):U[j]=U[j+1]*move('R',j,1)/(r-j)
 for m in range(n,-1,-1):
  if m!=n:L=move('NS',m,1).T*L/(n-m)
  if not len(x(m)):continue
  A=L*c(n)
  G+=A.T*A
  T=S.zeros(len(y(r)),len(x(m)))
  for j in range(n):
   T+=(-1)**j*(U[j]*b(m,j))
  mc+=(-1)**(n-m)*T*(c(m).inv()*A)
 metric=S.diag(*[R(1,2) if len(v)%2 else 1 for v in y(r)])
 H=-b(n,r).T*metric*mc
 check(H==H.T)
 return G,4*(2*n-1)*H

def inertia(m):
    # No zero pivots in the four tests. LDL via successive rational Schur complements.
    signs=[]
    while m.rows:
        pivot=m[0,0]
        check(pivot!=0)
        signs.append(int(S.sign(pivot)))
        m=m[1:,1:]-m[1:,:1]*m[:1,1:]/pivot
    return signs


def overlaps(g,h):
    # Weight of the normalized twelfth derivative of T in each Ritz eigenline.
    check(ww(14)[0]==(1,)*12+(2,))
    check(inertia(h-14*g).count(-1)==2)
    for i,lo_lam,hi_lam,lo,hi in [
            (0,'4.83645897475','4.83645897477','.9716','.9717'),
            (1,'12.67489366478','12.67489366480','.1961','.1962')]:
        l,r=map(R,[lo_lam,hi_lam])
        check(inertia(h-l*g).count(-1)==i)
        check(inertia(h-r*g).count(-1)==i+1)
        z=l-R('.000001')
        value=(g[:,0].T*(h-z*g).inv()*g[:,0])[0]/g[0,0]
        lower=(value-1)*(l-z)
        upper=(value+1)*(r-z)
        print('Ritz',i+1,'squared overlap within',float(lower),float(upper))
        check(R(lo)**2<lower<upper<R(hi)**2)
    check(R('12.675')*R('4.5')*R('1.31')<R('8.645')**2)

if __name__=='__main__':
    check(matrices(2)==(S.Matrix([[4]]),S.Matrix([[R(45,2)]])))
    g,h=matrices(14)
    check(g.rows==16 and h==h.T and g==g.T and 8*h[0,0]==45*g[0,0])
    check(inertia(g)==[1]*16)
    check(inertia(h)==[1]*16)
    print('Level 14: 16 independent trial directions. Both forms strictly positive.')
    for rate,mass,count in [('4.8365','5.34',1),('12.675','8.645',2)]:
        signs=inertia(h-R(rate)*g)
        print('H -',rate,'G signs',signs,'mass below',mass)
        check(signs.count(-1)==count)
        check(R(rate)*R('4.5')*R('1.31')<R(mass)**2)
    check(R(16,15)*(R('11.003')+R(1,24))/9<R('1.31'))
    overlaps(g,h)
    print('All rational inertia and overlap checks passed.')

