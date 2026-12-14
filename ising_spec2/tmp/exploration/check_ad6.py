import sys;sys.path.insert(0,'.')
import ad4_geometry as g
import math as m
def target(x):
 a=m.cos(m.pi/6);b=.5;f=a+2*m.sin(8*m.pi/30)
 return [g.Q(str(y)) for y in [a,b,f,-b,-a,b]]+[0]*6
g.target=target
for c1,c2,c3,c4,T,U in [(2,2.618,2,2.618,2,2),(2,2.618,2,2.618,2.618,2.618),(2.618,2.618,2,2.618,2,2),(2,2.753,2,2.618,2,2),(2,2.753,2,2.753,2.618,2.618),(2.618,2.618,2.618,2.618,2,2)]:
 g.gaps=lambda i:[round(y*1000) for y in [c1,c2,c3,c4,2.753,T,U]]
 g.search_data.cache_clear()
 print(g.gaps(0))
 for pk in range(6):
    ctx=0,pk,'S',0
    try:
        z=g.find(ctx)
        print(pk,round(float(g.verify(ctx,z)),5))
    except Exception as e:print(pk,str(e)[:60])

