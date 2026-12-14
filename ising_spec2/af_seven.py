"""Auxiliary checks at the AF -> r_7 configuration. No magnetic nonvanishing assumed."""
from ward_pairs import P,mod,z,r,sub,mul,gcd,inv,conj,val,check,chi
from flint import arb,ctx
ctx.prec=160

def triple(i):
    # A,A,Y with both total components H. v is Y's negative component.
    # Write p_j of remaining two with sum s and product sv/d.
    H=r(7);M=r(i)
    s=[H,P([-1])];d=[(-M*M)%mod,H];v=[P([]),P([1])]
    p0=[P([2])];p1=s;D=[P([1])];rows={}
    for j in range(2,12):
        p0,p1=p1,sub(mul(p1,mul(s,d) if j%2==0 else s),mul(p0,mul(s,v)))
        if j%2==0:D=mul(D,d)
        if j in (7,11):
            rows[j]=sub(p1,mul(D,[r(7,j)]+[P([])]*(j-1)+[-r(i,j)*inv(M**j%mod)%mod]))
    g=gcd(rows[7],rows[11])
    print('AAY',i,'degrees',len(rows[7])-1,len(rows[11])-1,'monic gcd',g)
    check(g==[P([1])])
    check((r(i,7)*inv(M**7%mod)*H**7-r(7,7))%mod!=0)
def cross():
    H=r(7)
    # removing an opposite pair between the AA and AAA groups
    for j in (13,-7):
        x=z(j)
        y=H-x;v=y*inv(H-z(-j))%mod
        a,b=P([2]),y
        for l in range(2,8):a,b=b,(b*y-v*a)%mod
        d=(b+x**7)%mod
        print('seventh charge minus conjugate, angle',j,'coefficient at zeta', (d-conj(d))[1])
        check(d!=conj(d))
def geometry():
    g=arb.pi()/30
    H=val(r(7));A=val(r(1));B=val(r(2));C=val(r(3));D=val(r(4));F=val(r(5))
    check(2*C>1+F and 2+B<1+F and 2+C>1+F and 1+2*B>1+F)
    check(1+C>arb('2.989') and 1+C<arb('2.998') and 1+B>arb('2.618'))
    check(H>arb('3.89') and H<1+F and H>B+C)
    check(val(r(7,11))<0 and val(r(2,11))>0 and val(r(2,11))<B**11)
    check(val(r(3,11))>0)
    for j in [1]+chi:
        check((z(3*j)+r(5,j)*z(-j)-r(7,j))%mod==0)
    # every Ward solution at X,H above the allowed Y threshold
    for X,j,L in [(A,1,[r(8),r(4)+r(3),r(6),r(5)]),
                  (B,2,[r(6)+r(3),r(8),r(7),r(6),r(2)+r(1),r(4)])]:
        for w in L:
            check((w+r(j)-r(1)-r(5))%mod==0 or val(w)+X>1+F)
    a=(3*g).cos();f=F*g.cos();k=(3*g).sin()
    print('a, f, k, H',*(x.str(13) for x in (a,f,k,H)))
    for i,j,t in [('2.98','2.989','.0037'),('2.618','2.998','.001'),('2','3.04','.0092')]:
        i=arb(i);j=arb(j)
        v=(i-a)*(j-f)-k*k
        check(i>a and j>f and v>arb(t))
        print('margin',v.str(12))
if __name__=='__main__':
    geometry()
    for i in (1,2):triple(i)
    cross()
    print('PASS')
