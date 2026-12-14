"""Extra certificates at the AA threshold without any charge factors."""
import ad4_geometry as g
from pathlib import Path
import json,sys
from fractions import Fraction as Q

path=Path('data/ad4_threshold.json')
def gaps(code):return [2000,2618,2000,2618,2000,2000,2000]
def target(h):
    f=2*g.point(6)[0] if h else 0
    return [0,1,f,-1,0,1]+[0]*6
def main():
    g.gaps,g.target=gaps,target
    nodes=[(5,i,'T',h) for h in [0,1] for i in range(6)]
    if '--find' in sys.argv:
        path.write_text(json.dumps([g.find(k) for k in nodes],separators=(',',':')))
    data=json.loads(path.read_text())
    g.ck(len(data)==len(nodes))
    z=max(g.verify(k,c) for k,c in zip(nodes,data))
    g.ck(z<Q('.928'))
    print(len(nodes),'rational upper bounds, max',float(z))
if __name__=='__main__':main()
