import ad4_geometry as g
from f3_geometry import point, Q
b,c,d=2000,2618,2753
B=2*point(6)[0]
def target(a):
 return [m*y for m,j in zip([1,B,1],[5,-3,-21 if a<10 else 21]) for y in point(j)]+[0]*6
def gaps(i):
 z=[b,b,b,b,c,b,b]
 for j in range(4):
    if i&(1<<j):z[j]=c
 return z
def check():
 g.gaps,g.target=gaps,target
 for j in [0,1,2,4,8,3,5,6,9,10,12,15]:
    try:print(j,max(float(g.verify(k,g.find(k))) for k in [(j,i,'full',0) for i in range(6)]),flush=True)
    except Exception as e: print(j,str(e)[:45],flush=True)
if __name__=='__main__':check()

