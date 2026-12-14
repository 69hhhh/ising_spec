from ward_pairs import rem
"""Leading terms for a movable off-shell A leg.  Q(zeta_60) arithmetic, prime reduction for rank and gcd."""
from dd_eight import (P,r,z,mod,inv,check,sub,mul,scale,gcd,val,chi,add,
                      prod,quotient,O,E,X,interpolate,Syl,prime,red,remgcd,fmpz,
                      A,B,C3,D,F,G,H,M,coeff,pair,arb)
from math import comb
from itertools import permutations



def L(j):
    a=[2*E];b=[E]
    for k in range(2,j+1):a,b=b,sub(b,mul(X,a))
    return b
def table4(i,v):
    q={}
    for j in (7,11,13):
        q[j]=sub(L(j),[(coeff(i,j)*v**j+coeff(mm,j)*(E-v)**j)%mod])
    return q
def find4(i,m):
    global mm
    mm=m
    rows=[table4(i,k*E) for k in range(82)]
    vals=[]
    for j in [11,13]:
        n=3*j+(j//2)*7
        T=interpolate([Syl(h,j) for h in rows[:n+1]])
        check(len(T)-1==(35 if j==11 else 42))
        vals.append(T)
    def remove_root(v,count):
        for k in range(count):
            for a in range(2):vals[a]=quotient(vals[a],[-v,E])
    def rm(v):
        n=0
        while all(not rem(q,[-v,E]) for q in vals):
            remove_root(v,1);n+=1
        return n
    print(i,m,rm(E))
    for t in range(60):
        a=prod(r(i),z(t));v=prod(a,inv(a+r(m)))
        h=rm(v)
        if h:
            q=table4(i,v)
            g=gcd(gcd(q[7],q[11]),q[13])
            print(t,h,len(g)-1,g[0]==O)
    print('gcd',gcd(*vals))
for i,m in [(1,3)]:find4(i,m)

