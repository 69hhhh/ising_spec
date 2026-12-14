"""Two paths through ABD. Cyclotomic incidences and strict projection inequalities."""
from ward_pairs import r, z, mod, check, val, conj, arb, chi
a,b,c,d,f,g,h,j=[r(i) for i in range(1,9)]
A,B,C,D,F,G,H,J=map(val,(a,b,c,d,f,g,h,j))
def inc(*terms):
    for m in [1,-1]+chi:
        check(sum(k*r(abs(i),m)*z(t*m) for i,t in terms for k in [1 if i>0 else -1])%mod==0)
def mag(x,y,k):
    return (x*x+y*y+2*x*y*(arb.pi()*k/30).cos()).sqrt()
def main():
    inc((1,6),(1,-6),(-2,0))
    inc((1,-6),(2,2),(-4,-1))
    inc((1,6),(4,-1),(-6,1))
    inc((2,0),(2,2),(-6,1))
    inc((1,-6),(4,1),(-6,-1))
    inc((2,2),(6,-1),(-8,0))
    inc((4,1),(4,-1),(-8,0))
    L=arb("4.989");l=arb("3.4");u=arb("2.618")
    E=arb(".213")
    check(l<1+D and 2*B<l<1+C+1 and 2*D<B+G<L<3+C)
    check(1+B+D>L and D+B-1<l and u-D>E and 2-B>E)
    check(val(r(4,7))<0)
    check(0<D-u/2<u/2 and mag(1,D-u/2,27)<2-u/2)
    t=(1+u-D)/2
    check(0<1-t<t)
    for x,y,m,n in [(D,D,u,u),(B,G,arb(2),2*B)]:
        w=(m+n-l)/2
        z=arb(".91")
        print("projection",mag(x,z,25).str(12),(m-w).str(12),(y-z).str(12),(n-w).str(12))
        check(0<z<w and mag(x,z,25)<m-w and y-z<n-w)
    check(mag(B,D,1)>4)
    p=1+B+D-L
    q=2*(arb.pi()*7/60).sin()
    k=arb("3.237");v=arb("1.5");w=8+2/E
    check(2*(1+1/B)<k and 2*(1+1/D)<k and q>(k*p).sqrt())
    minimum=v*q*q-w*p-(v*q)**2*k/(v*k+w)
    print("delta",p.str(12),"minimum",minimum.str(12))
    check(minimum>arb(".0128"))
    M=B+D
    e=(L-2)/2
    y=(u-2)/2
    check(M/2>e and M/2+abs((B-D)/2+y)<2+y)
    print("long", (M/2+mag(1,M/2-e,7)).str(12))
    check(M/2+mag(1,M/2-e,7)<arb("3.439")<2+e)
    print("PASS")
if __name__=="__main__":main()
