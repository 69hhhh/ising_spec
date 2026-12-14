"""Short-time bounds for the three-A form factor at the AC residue."""
import ad4_geometry as g
from ad4_geometry import Q,point,Path,json,sys,ck
file=Path('data/ac_short.json')
def angles(h):
    if h<0:return [Q(0),Q(0),h]
    return [(1-h)/2,(h-1)/2,-(3+h)/2]
def target(h):
    return sum([point(t) for t in angles(h)],[])+[0]*6
def gaps(code):
    return [2000,2000,2000,3000,2000,2000,2000]
def geometry():
    g.target=target;g.gaps=gaps
    keys=[(0,j,'S',h) for h in (list(range(5))+list(range(-4,-61,-2))) for j in range(6)]
    if '--find' in sys.argv:
        tree=[g.find(k) for k in keys]
        file.write_text(json.dumps(tree,separators=(',',':')))
    proof=json.loads(file.read_text())
    ck(len(keys)==len(proof))
    result=[0,0]
    for k,t in zip(keys,proof):
        j=int(k[3]<0)
        z=g.verify(k,t)
        result[j]=max(result[j],z)
    for j,v in enumerate(result):
        # at most one angle of slope one, or three of slope 1/2 with mesh 1/2
        b=v+Q(22,210)**2*(1 if j else Q(3,16))/16+Q(3,2)*Q('.000121')
        print('case',j,'maximum',float(v),'with mesh and boost',float(b))
        ck(b<1)
    print(len(keys),'short-time checks')
def length():
    from flint import arb as A,ctx
    ctx.prec=96
    z=(A('.031')/2).cosh()
    ck(z<A('1.000121'))
    U=A(0)
    for j in range(512):
        h=A(j).union(A(j+1))/256
        t=((h-1)*A.pi()/60).cos()*z
        b=(3+h)*A.pi()/60
        V=t+(((t-A('.5'))+z*b.cos())**2+(z*b.sin())**2).sqrt()
        U=max(U,V.upper())
    print('long-time bound',U.str(12))
    ck(U<A('2.495'))
    ck((A.pi()/60).sin()**2/2>A('.00136'))
    ck(A('.031').cosh()<A('1.000481'))
if __name__=='__main__':
    length()
    geometry()
