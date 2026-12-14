"""Small oblique torus estimates for twist.tex, matrix allowances as in m2_plane.tex."""
from ratio_cylinders import diag,getHV,schur,need,arb,ctx,w
from pathlib import Path
from math import ceil

def estimate(t,x):
    D=(t*t+x*x).sqrt()
    g=9*(D/w)**(arb(15)/8)
    gf=float(g)
    need(abs(g-arb(gf))<arb('1e-14') and 0<g<9)
    s=w*w*t/(D*D)
    cap=7-arb('1.5')*g
    total=arb(0)
    for p in range(7):
        H,V=getHV(12,p,20,gf)
        S=schur(12,p,20,7,gf)
        ev=diag(H-S)[0]
        if p==0:
            e0=arb(float(diag(H)[0][0]))+arb('.000001')
        for y in ev[int(p==0):]:
            lo=cap.min(arb(float(y))-arb('.000502'))
            total+=(1+int(p!=0))*(-s*(lo-e0)).exp()
    need(arb('.93')*s>arb('.4'))
    total+=2*(1/arb('.2').sinh()+s*(arb('1.5')*g+e0)-(arb('.93')*s-arb('.4'))*7).exp()
    val=1+ceil(float(total*10**22))
    need(total*10**22<val)
    return val

if __name__=='__main__':
    rows=[]
    for j in range(16):
        row=[estimate(arb('1.25')+arb('.15')*j,arb('.4')*k) for k in range(3)]
        print(j,*row,flush=True)
        rows.append(row)
    Path("tmp/twist_small.txt").write_text(''.join(' '.join(map(str,row))+'\n' for row in rows),encoding='ascii')
