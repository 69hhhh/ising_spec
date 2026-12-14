"""Additional finite cylinder comparisons for mass_ratio.tex.
Uses the binary64 / rational / Schur error allowances in m2_plane.tex §10.
"""
from verify_plane import diag, getHV, schur, np, need
from flint import arb, ctx
from collections import Counter
from math import floor, ceil
ctx.prec = 144
w = 2*arb.pi()

def scaled(t, pmax):
    b = arb(t)
    g = 9*(b/w)**(arb(15)/8)
    gf = float(g)
    need(abs(arb(gf)-g) < arb('1e-14'))
    # Floor for the first excitation in each momentum sector.
    limits = ['2.8'] if pmax == 0 else ['5.32','5.59','6.3','7.4','7.4','7.4','7.4']
    dim = 0
    for p in range(pmax+1):
        H,V = getHV(12,p,20,gf)
        S = schur(12,p,20,7,gf)
        a = diag(H-S)[0]
        if p == 0:
            e0 = arb(float(diag(H)[0][0]))+arb('0.000001')
            need(e0 < arb({'.7':'-.098','2.95':'-2.390','3.65':'-3.681'}[t]))
            if t == '.7':
                need(a[0] > -.09899)
        first = int(p==0)
        for i,v in enumerate([limits[p], '7.4']):
            need((7-arb('1.5')*g-e0)*w/b > arb(v))
            need((arb(float(a[first+i]))-arb('.0005')-e0)*w/b > arb(v))
        dim += (1+(p!=0))*len(a)
    need(dim < 5000)
    a = w*w/b
    D = pmax+1
    tail = 2*(1/arb('.2').sinh()+a*(arb('1.5')*g+e0)-(arb('.93')*a-arb('.4'))*D).exp()
    top = (-w*arb(limits[0])).exp() + 5000*(-w*arb('7.4')).exp()
    if pmax:
        top += 2*sum((-w*arb(v)).exp() for v in limits[1:3])
    need(top+tail < arb('1e-6' if not pmax else '5e-15'))
    print('circumference',t,'dim',dim,'R_t(w)-1 <',top+tail,flush=True)

def large():
    bounds = Counter()
    count = 0
    # Outward rounding on the 1e-4 grid after all spectral allowances.
    for p in range(16):
        N = 24 if p == 0 else 20 if p <= 12 else 18
        Q = 24 if p <= 4 else 32 if p <= 14 else 34
        H,V = getHV(N,p,Q,9)
        j = int(p==0)
        hi = diag(H)[0][j:]+11.008002
        lo = np.zeros_like(hi)
        for c in ([12.5,16.45] if p<=12 else [14.6]):
            a = diag(H-schur(N,p,Q,c))[0][j:]
            lo = np.maximum(lo,np.minimum(a-.000501+10.992,c-2.508001))
        need(np.all(lo<=hi) and min(lo)>5.30)
        for l,r in zip(lo,hi):
            bounds[floor(10000*l)-1,ceil(10000*r)+1 if l<7 else 0] += 1+(p!=0)
        count += (1+(p!=0))*len(H)
    need(count==11554)
    t,u,c = map(arb,('2.6','.35','5.5'))
    peak = c+(1+4*u/t).log()/u
    need(peak<7)
    def f(z):
        return (-t*z).exp()*(1-(u*(c-z)).exp())**4
    S = arb(0)
    A = arb(0)
    for (l,r),mult in bounds.items():
        lo,hi=arb(l)/10000,arb(r)/10000
        S+=mult*(-t*lo).exp()
        U=f(lo)
        if r:
            U=U.max(f(hi))
            if not (peak<lo or peak>hi):
                U=U.max(f(peak))
        A+=mult*U
    tail=arb(0)
    for k0 in (1,2):
        a=[1]+[0]*64
        for k in range(k0,65,2):
            for _ in range(2):
                for j in range(64,k-1,-1):
                    a[j]+=a[j-k]
        tail+=sum(a[k]*(-t*(arb('.93')*k/2-arb('2.51'))).exp() for k in range(32,65,2))
    tail+=2*(1/arb('.2').sinh()+t*arb('2.51')-32*(arb('.93')*t-arb('.4'))).exp()
    print('R_w(2.6)-1 <',S+tail,'f-trace <',A+tail,'tail',tail,flush=True)
    need(S+tail<arb('3.8e-6') and A+tail<arb('2.241e-9'))

if __name__=='__main__':
    scaled('.7',0)
    scaled('2.95',6)
    scaled('3.65',6)
    large()


