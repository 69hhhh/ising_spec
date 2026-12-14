from tcs import *
def series(a,i,j,N=18):
 return np.array([sum((el(t,i)*el(t,j) if a else el(i,t)*el(j,t)) for t in basis(a,m*(2-a))) for m in range(N)])
from scipy.special import binom
for a in [0,1]:
 f=series(a,(),())
 print(a,f[:10])
 z=np.arange(18);u=binom(.125,z)*(-1)**z
 if a:
    u=np.convolve(np.where(z%2==0,binom(.125,z//2)*(-1)**(z//2),0), binom(-.5,z))[:18]
 for s in ([(),(1,),(3,),(1,3),(1,5)] if not a else [(),(2,),(4,),(2,4)]):
    for t in [(),s]:
        f=series(a,s,t)
        print(s,t,np.convolve(f,u)[:14].round(6))
