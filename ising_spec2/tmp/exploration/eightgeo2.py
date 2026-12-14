import sys
sys.path.insert(0,'.')
import bd_geometry as bd, ad4_geometry as g
from bd_geometry import Q,point,sub,add,combo,dr,r,yz
B=2*point(6)[0];D=B*2*point(7)[0]
M=2*D*point(1)[0];k=D*point(1)[1];K=B*point(2)[1]
b,c,d,e,l=2000,2618,2752,2860,3500
def target(n):
    m=Q("2.4") if n==0 else M
    return [m/2,k,m/2,-k,-(m-B)/2,K]+[0]*6
def gaps(n):return table[n]
table=[
[c,c,b,l,d,b,b],
[c,c,b,l,l,b,b],[d,c,b,l,d,b,b],[c,d,b,l,d,b,b],
[c,c,b,l,l,c,c],[d,c,b,l,d,c,c],[c,d,b,l,d,c,c],
[c,c,c,l,l,b,b],[d,c,c,l,d,b,b],[c,d,c,l,d,b,b],
[c,c,c,l,l,c,c],[d,c,c,l,d,c,c],[c,d,c,l,d,c,c],
[c,c,b,l,l,3500,3500],[d,c,b,l,d,3500,3500],[c,d,b,l,d,3500,3500]]
def choices(n,side):
    i,j=gaps(n)[2*side:2*side+2]
    z=1/(Q(i+j,1000)-M)
    if i==j==c and not side:z*=Q(1001,1000)
    f=2*K if side else 2*k
    q=(round(((B if side else 0)+(2*side-1)*Q(i-j,1000))*z*10**9),round(f*z*10**9))
    return [q,None] if i==j==c and not side else [q,(10**9,0),(-10**9,0)]
def nodes(n):
    modes=['full'] if n==0 else [(u,v) for u in choices(n,0) for v in choices(n,1)]
    for mode in modes:
        for pk in range(6):yield n,pk,mode,n*2
def patch():
    g.gaps,g.target,g.base=gaps,target,bd.base
    bd.gaps,bd.target=gaps,target
    g.search_data.cache_clear()
def test(n):
    top=0
    for z in nodes(n):
        try:
            a=bd.find(z)
            top=max(top,float(g.verify(z,a)))
        except Exception as t:
            print(n,gaps(n),z,str(t),flush=True);return
    print(n,gaps(n),'passed',top,flush=True)
table=[[c,c,b,3400,d,b,b]]+[[i,j,p,q,t,b,b] for p,q in [(b,l),(c,3400)] for i,j,t in [(c,c,l),(c,d,d),(d,c,d)]]
if __name__=="__main__":
 patch()
 print(float(k),float(K),float(M),choices(1,0),choices(1,1),flush=True)
 for n in range(len(table)):test(n)


