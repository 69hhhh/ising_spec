import sys;sys.path.insert(0,'.')
import ad4_geometry as g
from math import *
gma=pi/30;B=2*cos(6*gma);D=2*B*cos(7*gma);C=2*cos(gma)
g.target=lambda x:targetvals
def run(legs,angles,configs,mode='full'):
 global targetvals
 zs=[z*complex(cos(t*gma),sin(t*gma)) for z,t in zip(legs,angles)]
 assert abs(sum(zs))<1e-6,zs
 print('legs, angles',legs,angles,'cuts',*[abs(zs[0]+z) for z in zs[1:]],flush=True)
 targetvals=[g.Q(str(y)) for z in zs[:3] for y in (z.real,z.imag)]+[0]*6
 for config in configs:
    g.gaps=lambda i:[[2000,2618,2753][int(j)] for j in str(config)]
    g.search_data.cache_clear()
    ans=[]
    for pk in range(6):
        ctx=0,pk,mode,0
        try:
            z=g.find(ctx)
            ans.append(round(float(g.verify(ctx,z)),6))
        except Exception as ex:
            ans.append('bad');break
    print(config,ans,flush=True)
if __name__=='__main__':
 run([1,B,B,B],[5,-3,23,37],['0000100','0000111','0000122','2200122','0020100','0002100','0020122','0002122','0010111','0001111','0011111'])
 run([1,B,1,D],[5,-3,43,26],['0001100','0001111','0001122','0002100','0011100','0002122','0011122'])
