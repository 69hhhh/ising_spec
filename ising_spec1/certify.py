"""Integer certificate. NumPy object arrays contain Python integers."""
from math import isqrt
import numpy as np
from scan import model
S=10**100
def up(x,y):
    return (x+y-1)//y
def check(w,b,t,r,s):
    n,z,k,c=model(w,b)
    N=len(n)
    q=isqrt(2*S*S)-S
    def base(hi):
        div=up if hi else int.__floordiv__
        a=np.zeros((N,N),dtype=object)
        for f in c[::-1]:
            a=(a*(q+hi)+hi*(S-1))//S+f.astype(object)*S
        D=np.array([div((q+hi)**int(i)*(b-1)**int(j)*S,S**int(i)*b**int(j)) for i,j in zip(k,z)],dtype=object)
        return (a*D+hi*(S-1))//S
    L,U=base(0),base(1)
    def mul(A,B,h):
        return (A@B+h*(S-1))//S
    P,V=L,U
    m=128
    for _ in range(7):
        P,V=mul(P,P,0),mul(V,V,1)
    v=P@P.sum(1)
    lo=min((L@v)//v)
    hi=max(((U@v)+v-1)//v)
    rem=up(int(V.trace())*S**m,lo**m)-S
    if not (0<=rem and rem*1000**m<S*r**m and r<1000):
        raise ArithmeticError(('gap',rem/S))
    Z=z.astype(object)
    A,B=np.eye(N,dtype=object)*S,np.eye(N,dtype=object)*S
    raw=[]
    for j in range(t+4):
        def val(X,Y,d):
            return int(((X*Z)*(Y*Z).T).sum())*S**(m+j-1)//int(d)**(m+j)
        raw.append((val(P,A,hi)-w*w*rem,val(V,B,lo)+1))
        A,B=mul(A,L,0),mul(B,U,1)
    mean=int((V.diagonal()*Z).sum())*S**m
    a=int((P.diagonal()*Z).sum())*S**m//hi**m-w*rem
    bmax=up(mean,lo**m)
    K=[(l-up(bmax*bmax,S),u-a*a//S) for l,u in raw[t:]]
    H=[(1000*y-s*X,1000*Y-s*x) for (x,X),(y,Y) in zip(K,K[1:])]
    det=H[0][0]*H[2][0]-max(map(abs,H[1]))**2
    if not (a>0 and s*1000>r*r and min(x for x,y in H)>0 and det>0):
        raise ArithmeticError(('witness',det/S**2))
    print(w,b,t,r,s,'width',max(y-x for x,y in K)/S,'K',[x/S for x,y in K],'det>',det/(10**6*S*S)-1e-18)
if __name__=='__main__':
    check(8,10,2,515,290)
    check(10,16,3,610,390)
    check(12,24,4,680,470)
