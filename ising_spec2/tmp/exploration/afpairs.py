from acf import z,p
from flint import nmod_poly
def calc(i,k,j):
 y=nmod_poly([0,1],p)
 def r(i,j=1):
    return sum(pow(z,v*j,p) for v in [[],[0],[6,-6],[1,-1],[],[2,0,-2]][i])%p
 def P(i,k):
    a=y+r(i)**2-r(k)**2
    b=r(i)**2*y
    def po(v,D):
        c,d=y**0,y*0
        for t in range(j):c,d=c*v-b*d*D,d*v+c*D+a*d*D
        return c,d
    c,d=po(0,1)
    f,g=po(y,-1)
    c=c*(r(i,j)*pow(r(i),-j,p)%p)+f*(r(k,j)*pow(r(k),-j,p)%p)
    d=d*(r(i,j)*pow(r(i),-j,p)%p)+g*(r(k,j)*pow(r(k),-j,p)%p)
    return 2*c+a*d,c*c+d*(a*c+b*d)
 t,q=P(1,5)
 u,h=P(i,k)
 a=t-u;b=h-q
 return b*b+a*(b*t+a*q)
def cand(x):
 for h in range(31):
    if (1+F*F+F*(pow(z,h,p)+pow(z,-h,p))-x)%p==0:return h
F=(1+pow(z,2,p)+pow(z,-2,p))%p
for i,k in [(1,1),(1,2),(1,3),(2,2),(2,3)]:
 G=calc(i,k,7).gcd(calc(i,k,11))
 print(i,k,[(cand(int(-Q[0])),Q,e) for Q,e in G.factor()[1]])
