"""Four-leg upper bounds for two ways to evaluate the fourth residue."""
from pathlib import Path
from fractions import Fraction as Q
from f3_geometry import point
import ad4_geometry as g
import json, sys
file=Path('data/add_geometry.json')
b,c,d=2000,2618,2753
B=2*point(6)[0]
def target(n):
    w=[(1,5),(1,3),(1,-9)] if n==0 else [(1,5),(B,-3),(1,-17)]
    return [m*y for m,j in w for y in point(j)]+[0]*6
def gaps(n):
    return [[b,b,b,c,b,b,b],[b,b,b,c,c,b,b]][n]
def main():
    g.gaps,g.target=gaps,target
    nodes=[(j,i,'full',j*2) for j in range(2) for i in range(6)]
    if '--find' in sys.argv:
        file.write_text(json.dumps([g.find(k) for k in nodes],separators=(',',':')))
    data=json.loads(file.read_text())
    g.ck(len(data)==len(nodes))
    for n in range(2):
        z=max(g.verify(k,c0) for k,c0 in zip(nodes,data) if k[0]==n)
        g.ck(z<Q('.9992'))
        print(n,'maximum',float(z))
    print(len(nodes),'rational bounds')
if __name__=='__main__':main()
