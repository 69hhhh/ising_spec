"""Four point certificates for the BBD and ADD vertices and the sixth mass."""
from pathlib import Path
from fractions import Fraction as Q
from f3_geometry import point
import ad4_geometry as g
import json, sys
file=Path('data/ad6_geometry.json')
b,c,d=2000,2618,2753
B=2*point(6)[0]; D=2*B*point(7)[0]
G=2*B*point(1)[0]
def target(n):
    if n<5:
        legs=[1,B,B,B] if n<4 else [1,B,1,D]
        angles=[5,-3,23,37] if n<4 else [5,-3,17,34]
        return [m*y for m,j in zip(legs,angles[:3]) for y in point(j)]+[0]*6
    m=G if n==5 else Q('2.4')
    delta=2*point(8)[1]
    a=(m-delta)/2;f=(m+delta)/2;k=Q(1,2)
    return [a,k,f,-k,-a,k]+[0]*6
def gaps(n):
    z=[b,b,b,b,c,b,b]
    if n<4:z[n]=c
    elif n==4:z[3]=c
    else:z=[b,c,b,c,d,b,b]
    return z
def main():
    g.gaps,g.target=gaps,target
    nodes=[(j,i,'full' if j<=4 or j==6 else 'S',j*2) for j in range(7) for i in range(6)]
    if '--find' in sys.argv:
        file.write_text(json.dumps([g.find(k) for k in nodes],separators=(',',':')))
    data=json.loads(file.read_text())
    g.ck(len(data)==len(nodes))
    for n in range(7):
        z=max(g.verify(k,c0) for k,c0 in zip(nodes,data) if k[0]==n)
        g.ck(z<Q('.999'))
        print(n,'maximum',float(z))
    print(len(nodes),'rational bounds')
if __name__=='__main__':main()
