"""DD to BG. Short-time bounds. Verification only needs integer and rational operations."""
import sys,json
from pathlib import Path
import bd_geometry as bd, ad4_geometry as g
from bd_geometry import Q,point
B=2*point(6)[0]
D=B*2*point(7)[0]
M=2*D*point(1)[0]
k=D*point(1)[1]
K=B*point(2)[1]
b,c,d,f,l=2000,2618,2752,3400,3500
table=[[c,c,b,f,d,b,b]]+[[i,j,p,q,t,b,b] for p,q in [(b,l),(c,f)]
                         for i,j,t in [(c,c,l),(c,d,d),(d,c,d)]]
file=Path('data/eight_geometry.json')
def target(n):
    m=Q("2.4") if n==0 else M
    return [m/2,k,m/2,-k,-(m-B)/2,K]+[0]*6
def gaps(n):return table[n]
def choices(n,side):
    i,j=gaps(n)[2*side:2*side+2]
    z=1/(Q(i+j,1000)-M)
    if i==j==c and not side:z*=Q(1001,1000)
    height=2*K if side else 2*k
    q=(round(((B if side else 0)+(2*side-1)*Q(i-j,1000))*z*10**9),round(height*z*10**9))
    return [q,None] if i==j==c and not side else [q,(10**9,0),(-10**9,0)]
def nodes(n):
    modes=['full'] if n==0 else [(u,v) for u in choices(n,0) for v in choices(n,1)]
    for mode in modes:
        for pk in range(6):yield n,pk,mode,n*2
def patch():
    g.gaps,g.target,g.base=gaps,target,bd.base
    bd.gaps,bd.target=gaps,target
    g.search_data.cache_clear()
def main():
    patch()
    everything=[item for n in range(7) for item in nodes(n)]
    if '--find' in sys.argv:
        data=[]
        for k0 in everything:
            data.append(bd.find(k0))
            if len(data)%30==0:print(len(data),flush=True)
        file.write_text(json.dumps(data,separators=(',',':')))
    data=json.loads(file.read_text())
    g.ck(len(everything)==len(data))
    for n in range(7):
        rows=[g.verify(k0,cert) for k0,cert in zip(everything,data) if k0[0]==n]
        worst=max(rows)
        g.ck(worst<Q('.99995'))
        print(n,table[n],len(rows),float(worst))
    print(len(everything),'rational certificates')
if __name__=='__main__':main()

