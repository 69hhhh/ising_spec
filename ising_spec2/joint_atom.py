from mass_matrix import columns, f, fac
from math import lcm,comb
from wick import wick
from two_bands import *
from time import monotonic
start=monotonic()
def trial(col):
    words,W,d=columns(40)
    dz=lcm(*d)
    v=[sum(y*x*(dz//b) for x,y,b in zip(row,col,d)) for row in zip(*W)]
    a,b=wick(11,40,v)
    print("resid finished",monotonic()-start,flush=True)
    z=f.climb(40,51,v)
    e=f.climb(40,51,W[0])
    Y=[e,z,a];den=[d[0]*4**11,dz*4**11,dz*b]
    g=Mat(3,3);n=51
    for k in range(n+1):
        if f.x(n-k):
            F=Mat(Y)*((fac(n)//fac(k))*4**(n-k))
            g+=F*F.transpose()
        if k<n:Y=[f.L(n-k,-1,u) for u in Y]
    def get(i,j):return g[i,j]*den[0]**2/(g[0,0]*den[i]*den[j])
    N=get(1,1)
    u=Mat([[x] for x in col])
    check(N==(u.transpose()*G*u)[0,0])
    t11=G[0,ww.index((11,))]/dec('.944')
    r11=dec('-.00004324')
    z=get(1,2)/N/t11
    dist=get(2,2)/N/t11**2-2*r11*z+r11**2
    print('norm',float(N),'center',float(z),'std',float(dist)**.5,flush=True)
    return z,dist


def verify():
    col=json.loads(Path('data/bands.json').read_text())[3]
    X,Y,H=read()
    r=dec('-.0010805');r11=dec('-.00004324');s11=G[0,ww.index((11,))]/dec('.944')
    F=X/t-r*G
    K=Y/t**2-2*r*X/t+r**2*G
    v=Mat([[q] for q in col])
    norm=(v.transpose()*G*v)[0,0]
    check(norm>0)
    def form(x,A,y):return (x.transpose()*A*y)[0,0]/norm
    ctr,dist=trial(col)
    d7=dec('.00001519');d11=dec('.000002844');m2=dec('166.517')
    check(0<form(v,K,v)<d7**2 and 0<dist<d11**2 and form(v,hmax*H,v)<m2)
    print('m2 upper, rms7, rms11',*[float(x) for x in (m2,d7,d11)])
    ix=[i for i,w in enumerate(ww) if set(w)<={7,11}]
    V=Mat([[int(j==i0) for i0 in ix] for j in range(len(ww))])
    check(len(ix)==14)
    J=(K+G*dec('.0003')**2).solve(F)
    N=G-F*J
    p=(V.transpose()*N*V).solve(V.transpose()*N*v)
    u=v-V*p
    w=J*u
    rem=form(u,G,u)-2*form(u,F,w)+form(w,K,w)
    wn=form(w,G,w)
    check(0<rem<dec('.12345')**2 and 0<wn<246**2)
    print('residual and w norm',float(rem)**.5,float(wn)**.5)
    # Expand at the center to cover the closed rectangles.
    coeff={}
    for k,i0 in enumerate(ix):
        a0,b0=ww[i0].count(7),ww[i0].count(11)
        for i in range(a0+1):
            for j in range(b0+1):
                coeff[i,j]=coeff.get((i,j),Q(0))+p[k,0]*t**a0*s11**b0*comb(a0,i)*comb(b0,j)*r**(a0-i)*r11**(b0-j)
    base=dec('9.11')
    for lim,d,e in [('13.94','.00010','.000040'),('13.40','.00010','.000040'),('13.05','.00024','.00010'),('13.00','.00030','.00012')]:
        L,c,h=map(dec,(lim,d,e))
        check(L<a+dec('8.6197') and c<abs(r) and dec('.021')+r>dec('.019'))
        U=sum(abs(x)*c**i*h**j for (i,j),x in coeff.items())
        f0=(L**2-m2-(base**2-a**2)*(d7/dec('.019'))**2)/(L**2-base**2)-(d7/c)**2-(d11/h)**2
        check(f0>0)
        low=arb(f0).sqrt()
        bound=arb(U)/arb(norm).sqrt()
        wt=(low-arb('.12345')-246*arb(d7)/low)/bound
        target,lv,ub={"13.94":(".000100",".4707","33.87"),"13.40":(".000032",".3270","33.87"),"13.05":(".0000013",".1963","45.57"),"13.00":(".000000070",".1604","49.78")}[lim]
        check(low>arb(lv) and bound<arb(ub) and wt>0 and wt*wt>arb(target))
        aux=(dec(lv)-dec(".12345")-246*d7/dec(lv))/dec(ub)
        check(aux>0 and aux**2>dec(target))
        print('L, half widths, v projection, polynomial, verified weight',lim,d,e,low.str(8),bound.str(8),wt.str(7),(wt*wt).str(7))
    check(m2+10**10*(d7**2+d11**2)<dec('168.91')<13**2)
    check(dec('168.91')<base**2+10**10*dec('.000093')**2)
    check((dec('5.33617')/base)**2<dec('.344'))
    # P_7 stationary only at 1/3 and 1 on this range.
    P7=lambda z:1-7*z+14*z**2-7*z**3
    check(P7(dec('.263'))>0 and P7(dec('.265'))<-dec('.002') and P7(dec('.344'))<-dec('.002'))
    # Taylor bound for P11 at .264.
    ps=(1,-11,44,-77,55,-11)
    co=[sum(ps[i]*comb(i,j)*dec('.264')**(i-j) for i in range(j,6)) for j in range(6)]
    check(co[0]+sum(abs(co[j])*dec('.001')**j for j in range(1,6))<-dec('.00099'))
    print('Joint ellipsoid and exclusion of the algebraic AA curve checked.')
if __name__=='__main__':verify()

