import sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
from ratio_cylinders import *
bands=[]
for p in range(16):
    N=24 if p==0 else 20 if p<=12 else 18
    Q=24 if p<=4 else 32 if p<=14 else 34
    H,V=getHV(N,p,Q,9)
    h=diag(H)[0]
    j=int(p==0)
    if p==0:print('G',diag(H-schur(N,p,Q,2.55))[0][0],flush=True)
    hi=h[j:]+11.003002
    lo=np.zeros_like(hi)
    for c in ([8.8,12.5,16.5] if p<=12 else [14.6]):
        a=diag(H-schur(N,p,Q,c))[0][j:]
        lo=np.maximum(lo,np.minimum(a-.000501+10.992,c-2.508001))
    need(np.all(lo<=hi) and min(lo)>5.30)
    for l,r in zip(lo,hi):
        bands.extend([(floor(10000*l)-1,ceil(10000*r)+1)]*(1+(p!=0)))
    print(p,lo[:4],hi[:4],flush=True)
np.save('tmp/exploration/latest.npy',np.array(bands)/10000)
