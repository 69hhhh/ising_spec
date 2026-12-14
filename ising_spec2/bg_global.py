"""BG: strict gap checks, block multiplicities, possible thresholds."""
from ward_pairs import r,val,check,arb,chi,z,mod,inv
from collections import Counter
A,B,C,D,F,G,H,J=map(val,[r(i) for i in range(1,9)])
def main():
    d=B+G
    check(4<d<5 and d<3*B and d<1+2*C and d<3+C)
    check(1+B+arb("2.418")>d and 2*arb("12.905")/arb("5.33617")>d)
    check(D<d-2<G and 1<G-B<B)
    check(4-B**2-G*(2-arb(".98")*B)>arb(".04"))
    check(G<2*B and 2*B-G>arb(".0175"))
    L=(2+B-G)/2
    check(0<2-L-B<L)
    eta=B-1
    check(d/2+abs((B-G)/2+eta)<2+eta)
    for j in [1]+chi:
        check(r(2,j)!=0 and (r(2,j)*r(3,j))%mod==r(6,j))
        check((r(2,j)*inv(r(2)**j%mod)-r(6,j)*inv(r(6)**j%mod))%mod!=0 if j!=1 else True)
    u=Counter()
    for t in [2,6,8,10,12,12,14]:
        u[t-1]+=1
        u[t+1]+=1
    print('blocks',u)
    check(u=={1:1,3:1,5:1,7:2,9:2,11:3,13:3,15:1})
    print('PASS')
if __name__=='__main__':main()

