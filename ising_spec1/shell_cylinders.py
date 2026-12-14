"""Additional cylinder bounds, using m2_plane.tex section 10 error margins."""
from ratio_cylinders import *
from pathlib import Path

def small(t):
    b=arb(t)
    g=9*(b/w)**(arb(15)/8)
    gf=float(g)
    need(abs(arb(gf)-g)<arb('1e-14'))
    floor0={ '1.4':'4.6','1.7':'5.08','2':'5.26','2.3':'5.31','2.9':'5.32','3.4':'5.32','3.9':'5.32'}[t]
    f=[floor0,'5.55','6.2']+['6.8']*4
    total=arb(0)
    count=0
    for p in range(7):
        H,V=getHV(12,p,20,gf)
        S=schur(12,p,20,7,gf)
        a=diag(H-S)[0]
        if p==0:e0=arb(float(diag(H)[0][0]))+arb('.000001')
        first=int(p==0)
        for i,v in enumerate([f[p],'6.8']):
            need((7-arb('1.5')*g-e0)*w/b>arb(v))
            need((arb(float(a[first+i]))-arb('.0005')-e0)*w/b>arb(v))
        count+=(1+(p!=0))*len(a)
    need(count<1000)
    a=w*w/b
    total+=2*(1/arb('.2').sinh()+a*(arb('1.5')*g+e0)-(arb('.93')*a-arb('.4'))*7).exp()
    total+=(-w*arb(f[0])).exp()+2*sum((-w*arb(v)).exp() for v in f[1:3])+1000*(-w*arb('6.8')).exp()
    print('circumference',t,'R_t(w)-1 <',total,flush=True)
    need(total<arb('4e-13' if t=='1.4' else '2e-14' if t=='1.7' else '7e-15'))

def main():
    for t in ['1.4','1.7','2','2.3','2.9','3.4','3.9']:small(t)
    bands=Counter()
    for p in range(16):
        N=24 if p==0 else 20 if p<=12 else 18
        Q=24 if p<=4 else 32 if p<=14 else 34
        H,V=getHV(N,p,Q,9)
        h=diag(H)[0]
        j=int(p==0)
        if p==0:
            need(diag(H-schur(N,p,Q,2.55))[0][0]-.000501>-11.003)
            need(h[0]+.000001<-10.992)
        hi=h[j:]+11.003002
        lo=np.zeros_like(hi)
        for c in ([8.8,12.5,16.5] if p<=12 else [14.6]):
            a=diag(H-schur(N,p,Q,c))[0][j:]
            lo=np.maximum(lo,np.minimum(a-.000501+10.992,c-2.508001))
        need(np.all(lo<=hi) and min(lo)>5.30)
        if p==0:
            need(hi[0]<5.35 and hi[1]<8.65 and lo[1]>8.61 and lo[2]>10.54)
        for l,r in zip(lo,hi):
            bands[(floor(10000*l)-1,ceil(10000*r)+1 if l<12 else 0)]+=1+(p!=0)
    need(sum(bands.values())==11553)
    path=Path('tmp')/'shell_bands.txt'
    path.parent.mkdir(exist_ok=True)
    path.write_text(''.join(f'{l} {r} {v}\n' for (l,r),v in sorted(bands.items())),encoding='ascii')
    print('verified 11553 excitation intervals, grouped in',len(bands),'bands')

if __name__=='__main__':main()

