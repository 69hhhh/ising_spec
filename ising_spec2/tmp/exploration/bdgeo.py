import sys
sys.path.insert(0,'.')
import ad4_geometry as g
from ad4_geometry import Q,combo,dr,yz,sub,add,r,point
B=2*point(6)[0];D=2*B*point(7)[0]
a=B*point(3)[0];f=D*point(2)[0];m=a+f;delta=f-a;k=Q(1,2)
def target(u):return [a,k,f,-k,-a,k]+[0]*6
old=g.base
Q1=Q('.30');Q2=Q('1.402')
def base(pk,mode):
    yield from old(pk,mode if mode!='RR' else 'full')
    if mode=='RR':
        yield sub(yz([1,1,-1,-1])[0],add(r[0],combo([Q1,Q2],dr[5])))
g.target=target;g.base=base
def test(gs,mode,display=0):
    g.gaps=lambda _:gs
    g.search_data.cache_clear()
    t=0
    for pk in range(6):
        ctx=(0,pk,mode,0)
        try: t=max(t,float(g.verify(ctx,g.find(ctx))))
        except RuntimeError as e:
            info=e.args[0]
            if display:print(pk,info[1],info[3].round(4))
            t=max(t,info[1])
    print(mode,gs,round(t,6),flush=True)
if __name__=='__main__':
    b,c,d,e=2000,2618,2753,2999
    print(float(a),float(f),float(m),float(delta))
    for q in [d,e]:
        for v in [[b,c,b,c,q,c,c],[c,c,b,c,q,c,c],[b,e,b,c,q,c,c],[c,e,b,c,q,c,c],[c,e,b,c,q,e,e],[b,e,b,e,q,c,c]]:
            test(v,'S')
            if v[2:4]==[b,c]:test(v,'RR',v[5:]==[e,e])

