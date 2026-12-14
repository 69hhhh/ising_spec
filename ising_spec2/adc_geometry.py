"""Rational certificates for the ABAC intersection, units of the first mass."""
from pathlib import Path
from fractions import Fraction as Q
from f3_geometry import point
import ad4_geometry as g
import json, sys
file=Path('data/adc_geometry.json')
b,c,d=2000,2618,2753
B=2*point(6)[0]
def target(n):
    return [m*y for m,j in zip([1,B,1],[5,-3,-21]) for y in point(j)]+[0]*6
def gaps(n):
    return [[b,b,b,c,c,b,b],[c,b,c,b,c,b,b],[b,d,c,b,c,b,b],
            [c,b,b,b,d,b,b],[b,d,b,b,d,b,b],[b,b,d,b,d,b,b],
            [c,b,b,b,c,b,c],[b,c,b,b,c,b,c],[b,b,c,b,c,b,c],[b,b,b,b,d,b,c]][n]
def main():
    g.gaps,g.target=gaps,target
    nodes=[(j,i,'full',0) for j in range(10) for i in range(6)]
    if '--find' in sys.argv:
        file.write_text(json.dumps([g.find(k) for k in nodes],separators=(',',':')))
    data=json.loads(file.read_text())
    g.ck(len(data)==len(nodes))
    for n in range(10):
        z=max(g.verify(k,c0) for k,c0 in zip(nodes,data) if k[0]==n)
        g.ck(z<Q('.9991'))
        print(n,'maximum',float(z))
    print(len(nodes),'rational bounds')
if __name__=='__main__':main()
