"""Spin 7, exact Virasoro verification by two independent recursions.
The direct computation uses only ordinary words, Ward commutators and rationals.
The second computation checks the original Clifford-basis certificate.
"""
from fractions import Fraction as F
from functools import cache
from math import comb, factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ising_spec'))
import check_ising_currents as cl

def check(v):
    if not v:
        raise ArithmeticError("rational identity failed")

vac = F(0)
b = F(1,16)
words = [(1,)*6+(2,), (1,)*4+(2,2), (1,1,2,1,1,2),
         (2,1,1,1,1,2), (2,1,1,2,2)]
J = [0,0,0,-2049,1720]
U = [F(-396341,225),F(-4186,9),F(19124,9),F(76496,5),F(-38528,3)]
T = [1,0,0,0,0]
goal = [[F(2519632099145728,5),F(5092826618880)],
        [F(5092826618880),F(54486432000)]]

@cache
def act(n,w,h):
    # L_n acting on an ordinary word, with central charge 1/2.
    if n<0:return ((F(1),(-n,)+w),)
    if not n:return ((h+sum(w),w),)
    if not w:return ()
    k,r=w[0],w[1:]
    terms=[(c,(k,)+v) for c,v in act(n,r,h)]
    terms.extend(((n+k)*c,v) for c,v in act(n-k,r,h))
    if n==k:terms.append((F(n**3-n,24),r))
    return tuple(terms)

@cache
def plane(w,v):
    # <0|Y(w,1) v> on the vacuum module. Move the T contour onto v.
    if not w:return F(not v)
    k,r=w[0],w[1:]
    if k==1:return -(sum(r)+sum(v))*plane(r,v)
    return (-1)**k*sum(comb(j+k-1,k-2)*c*plane(r,y)
                  for j in range(-1,sum(v)+1) for c,y in act(j,v,vac))

@cache
def spin(u,v):
    # <u_sigma | sigma(1) | v_vac>.
    if u:
        k,r=u[0],u[1:]
        return ((b+sum(r)-sum(v)+k*b)*spin(r,v)
                + sum(c*spin(r,y) for c,y in act(k,v,vac)))
    if not v:return F(1)
    k,r=v[0],v[1:]
    return (sum(r)-b+k*b)*spin((),r)

@cache
def opposite(u,v):
    # <u_sigma | Y(v,1) | sigma>. Commute the positive modes first.
    if u:
        k,r=u[0],u[1:]
        return sum(comb(k+1,j+1)*c*opposite(r,y)
                   for j in range(-1,k+1) for c,y in act(j,v,vac))
    if not v:return F(1)
    k,r=v[0],v[1:]
    return (-1)**k*(sum(r)+(k-1)*b)*opposite((),r)

def partition_words(n,m):
    if n==0:yield ()
    for i in range(1,min(n,m)+1):
        for r in partition_words(n-i,i):yield (i,)+r

def main():
    bra=list(partition_words(7,7))
    for u in bra:
        check(sum(x*spin(u,v) for x,v in zip(U,words))
              ==sum(x*opposite(u,v) for x,v in zip(J,words)))
    print('B_7(U) = Res J sigma: all',len(bra),'ordinary-word pairings agree')
    for i,x in enumerate([U,T]):
        for j,y in enumerate([U,T]):
            check(sum(l*r*plane(v,w) for l,v in zip(x,words) for r,w in zip(y,words))==goal[i][j])
    print('Direct two-point coefficients',goal)
    _,ex=cl.bases('NS',8)
    _,cert=cl.solve(7,ex[8])
    check(cert['J']==[[v,list(w)] for v,w in zip(J,words) if v])
    C={tuple(w):F(v) for v,w in cert['C']}
    V={}
    for x,w in zip(U,words):
        cl.add(V,x/(16**len(w)*4**7*factorial(7)),cl.B(w,7))
    check(C==V)
    def vec(X):
        ans={}
        for x,w in zip(X,words):
            cl.add(ans,F(x)/4**len(w),cl.vir('NS',w))
        return ans
    def lower(V,n):
        return {w:sum(F(c,4)*V.get(v,0) for v,c in cl.move('NS',1,w)) for w in cl.states('NS',n-1)}
    def metric(X,Y):
        l,r=vec(X),vec(Y)
        tot=F(0)
        for j in range(9):
            tot+=sum(val*r.get(w,0) for w,val in l.items())/F(factorial(j)**2)
            if j<8:l,r=lower(l,8-j),lower(r,8-j)
        return tot
    for i,X in enumerate([U,T]):
        for j,Y in enumerate([U,T]):
            check(metric(X,Y)==goal[i][j])
    print('Clifford and Mobius checks passed')
    k=F(15,2048)
    mean=k*goal[0][1]/goal[1][1]
    variance=k**2*goal[0][0]/goal[1][1]-mean**2
    print('mean',mean,'variance upper',variance,'alignment',mean**2/(mean**2+variance))
    # h = 9/(2*pi), w = 2*pi, nu = rho/w
    second=F('0.004955')*F(675*81,8)
    weight=(F('7.7')**2-second)/(F('7.7')**2-F('5.31')**2)
    print('second moment upper',second,'weight lower',weight)
    check(weight>F('.817'))
    for t in [F('.605'),F('.765')]:
        check((mean-t)**2>variance*(1-weight)/weight)
    check(F('.605')<mean<F('.765'))
    print('0.605 < a_7(m1)/m1^7 < 0.765')

if __name__=='__main__':
    main()

