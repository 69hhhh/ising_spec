"""Check the new physical-strip separations. Exact cyclotomic arithmetic and Arb.
Uses arithmetic routines of ising_spec2, no saved outputs. Run python -B windows.py.
"""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/'ising_spec2'),str(here.parent/'ising_spec1'),
              str(here.parent/'ising_spec1'/'_deps')]
from af_known import (P,r,z,mod,inv,check,sub,mul,scale,gcd,val,chi,add,
                      prod,quotient,O,E,X,interpolate,Syl,prime,red,remgcd,fmpz)
from flint import fmpq, arb
from functools import cache
@cache
def e(i,j):
    return prod(r(i,j),inv(r(i)**j%mod))
def power(p,n):
    a=[E]
    for _ in range(n):a=mul(a,p)
    return a
def sample(i,k):
    global M,N,c,S
    M=(2*r(i)+r(k))%mod; N=(r(i)/2+r(k))%mod; S=prod(M,N)
    c={j:(2**j*r(i,j)+r(k,j))%mod for j in chi}
def triple(i,k):
    x,y=r(i),r(k)
    check(S!=prod(y,y))
    check(all(prod(e(a,7),M**7%mod)!=c[7] for a in [i,k]))
    a=[M,-E];d=[-prod(y,y),N]
    p0,p1=[2*E],a
    q=[]
    for j in range(2,14):
        p0,p1=p1,sub(mul(p1,mul(a,d) if j%2==0 else a),scale(mul(p0,mul(a,X)),prod(x,x)))
        if j in (7,11,13):
            q.append(add(scale(p1,e(i,j)),mul(power(d,j//2),[-c[j]]+[O]*(j-1)+[e(k,j)])))
    check(gcd(gcd(*q[:2]),q[2])==[E])
def table(v):
    a=M-v;d=[O,(N*v-E)%mod];t=[O,v];R={}
    a0=[[3*E],[a],sub([prod(a,a)],scale(d,2*E))]
    for j in range(3,14):
        a0.append(add(sub(scale(a0[-1],a),mul(d,a0[-2])),mul(t,a0[-3])))
        if j in (7,11,13):
            R[j]=add(a0[-1],[(v**j-c[j])%mod])
    return R
def four():
    check(S!=E)
    # Finite boundary with at most two nonzero variables, or ad=v.
    pol=[sub(add([O]*j+[E],power([M,-E],j)),[c[j]]) for j in (7,11)]
    check(gcd(*pol)==[E])
    vals=[]
    rows=[table(k*E) for k in range(82)]
    for j in (11,13):
        n=3*j+(j//2)*7
        T=interpolate([Syl(h,j) for h in rows[:n+1]])
        for _ in range(3):
            T=quotient(T,[-E,N])
            T=quotient(T,[-M,S,-N])
        vals.append(T)
    remgcd(*vals)
    h=table(inv(N))
    check(gcd(h[7],h[11])==[E])
    print('    AAAA reduced resultant degrees',*(len(x)-1 for x in vals))
def algebra():
    global M,N,c,S
    check(fmpz(prime).is_prime() and red(mod)==0)
    for i in range(1,8):
        for k in range(i+1,8):
            for j in chi: check(e(i,j)!=e(k,j))
    for i in range(1,8):
        for k in range(1,8):
            check(e(i,7)!=64*e(k,7))
            if i!=k:check(e(i,11)**3*e(k,7)*e(k,13)**2%mod!=e(k,11)**3*e(i,7)*e(i,13)**2%mod)
    # Upper thresholds. CD also used at AB -> D in ABC; CF and AH also use J.
    for i,k,cut in [(1,4,'3.41'),(2,3,'3.61'),(2,4,'4.03'),(3,3,'3.98'),
                    (1,6,'4.22'),(2,5,'4.58'),(3,4,'4.40'),(3,5,'4.95'),(1,7,'4.98')]:
        sample(i,k)
        print('pair',i,k,'cut',cut,flush=True)
        check(val(r(i)+r(k))<arb(cut))
        for y in range(1,5):
            if val(2*E+r(y))<arb(cut):triple(1,y)
        if val(E+2*r(2))<arb(cut):triple(2,1)
        if val(3*r(2))<arb(cut):triple(2,2)
        if val(3*E+r(2))>arb(cut) and arb(cut)>4:four()
        if arb(cut)>arb('4.61'):
            # additional channels ABC and AAAA, AAAB excluded at J by upstream lemmas
            u,v=(3,2) if i==3 else (4,1)
            for j in [1]+chi:
                check((r(i,j)*z(j*u)+r(k,j)*z(-j*v)-r(8,j))%mod==O)
    M=(2*r(1)+r(2)+3*r(3))%mod; N=(r(1)/2+r(2)+r(3)/3)%mod
    c={j:(2**j*r(1,j)+r(2,j)+3**j*r(3,j))%mod for j in chi}
    S=prod(M,N)
    print('ABC vs AAD')
    triple(1,4)
    print('known triple / quadruple samples PASS')






def geometry():
    A,B,C,D,F,G,H,J=[val(r(i)) for i in range(1,9)]
    g=arb.pi()/30
    L=arb('4.989')
    check(0 < A+B+D-L < arb('.034'))
    check(2-B>arb('.381') and arb('2.618')-D>arb('.213'))
    check(arb('.813')<2*(4*g).sin()<arb('.814'))
    d=arb('.034')
    check(2*d/(arb('.813')**2-arb('3.24')*d)<arb('.124'))
    check((arb('.814')+(arb('3.24')*d).sqrt())**2/2<arb('.66'))
    check(2*arb('.124')/arb('.381')<arb('.651'))
    for t in (1, arb('.124')/d):
        x=2*d*t/arb('.213'); y=2*d*t/arb('.381')
        check(max(x+y/2,y+x/2)<(arb('.41') if t==1 else arb('1.50')))
    check(2*arb('.41')*arb('1.50')/(1+arb('.906'))**2<arb('.339'))
    for i,k,l in [(B,D,A),(A,D,B)]:
        mu=i+k; v=(L-2)/2
        cost=mu/2+(l*l+(mu/2-v)**2+2*l*(mu/2-v)*(8*g).cos()).sqrt()
        check(cost<2+v)
        print('ABD spectator margin', (2+v-cost).str(9))
    check(1+B+C<arb('4.61') and 1+2*C<arb('4.98'))
    check(1+B+D>5 and 3+C>arb('4.98') and 2+F>arb('4.95'))
    check(arb('12.905')/arb('5.33617')>arb('2.418'))
    check(1+2*B>arb('4.22') and 3+B>arb('4.61') and 1+B+C>arb('4.58'))
    check(2+D>arb('4.40') and 1+2*C>arb('4.95'))
    check((B+G)<5 and 2*D<L)
    check(1+H<arb("4.90") and 2+F<1+2*C and 2+F<5)
    check(2+B<H and B+arb("2.418")>1+F and 1+D<H)
    check(val(r(7,11))<0)
    # CC -> H (on known cuts), AC -> D (when the unknown third leg occurs)
    for j in [1]+chi:
        for i,k,l,u,v in [(3,3,7,2,2),(1,3,4,9,4),(1,3,5,2,1),(1,5,7,3,1)]:
            check((r(i,j)*z(j*u)+r(k,j)*z(-j*v)-r(l,j))%mod==O)
    # H cannot be an A + D pair with the seven indicated chiral charges.
    # evaluate the seventh identity on both roots using interval enclosures
    for Yid in [4]:
        y=val(r(Yid))
        c=(H*H+1-y*y)/H
        for sign in [-1,1]:
            t=(c+sign*(c*c-4).sqrt())/2
            diff=t**7+val(r(Yid,7))*((H-t)/y)**7-val(r(7,7))
            check(abs(diff)>arb(".01"))
            print("A+D vs H, order 7 difference",diff.str(9))
    print('geometric margins PASS')
if __name__=='__main__':
    geometry()
    algebra()


