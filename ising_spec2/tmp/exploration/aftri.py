from acf import p,z,x,y,ctx,one
from flint import nmod_poly
def c(j):return (pow(z,j,p)+pow(z,-j,p))%p
def f(j):return 1+c(2*j)
def gen(i,j):return 1 if i==1 else c(6*j)
def univ(Q):
 a=Q.to_dict();return nmod_poly([int(a.get((j,0),0)) for j in range(1+Q.degrees()[0])],p)
def sols(i):
 F=f(1);Y=gen(i,1)
 a=F-x;b=(F*x-Y*Y)*y;d=x*y
 l=[3*one,a,a*a-2*b]
 H={}
 for j in range(3,20):
    l.append(a*l[-1]-b*l[-2]+d*l[-3])
    if j in [7,11,13,17,19]:
        H[j]=l[j]+(gen(i,j)*pow(Y,-j,p)%p)*x**j-f(j)
        print(j,H[j].degrees())
 G=None
 for j in (11,13,17,19):
    R=univ(H[7].resultant(H[j],1))
    G=R if G==None else R.gcd(G)
    print('res deg',R.degree(),'gcd deg',G.degree())
 print(G.factor())
 for Q,e in G.factor()[1]:
    if Q.degree()==1:
        b=int(-Q[0]);print('b',b,'mul',e,'angle',[t for t in range(60) if Y*pow(z,t,p)%p==b],'special',[t for t in (F,Y*Y*pow(F,-1,p)%p,0) if b==t])
    else:print('EXTRA',Q,e)
if __name__=='__main__':
 for i in (1,2):sols(i)
