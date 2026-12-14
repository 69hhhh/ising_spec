from bg_aab import *
from bg_ad import go as bd
for kind,fn,modes,t1 in [('XY',xy_go,[0,1,16,17,6,7,22,23],.96),('BD',bd,[0,1,16,17],.999),('mixed',go,list(range(8))+list(range(16,24)),.999)]:
    for mode in modes:
        Y=kind=='XY'
        n,L,H,M=fn(.01,1.02,.60 if Y else .75,t1,0. if Y else 2.4184,(1.191,.895,.655,.115)[(mode//2)%4] if Y else 2.837,mode,20000000,75)
        print(kind,mode,n,H,L,len(M),M[:1],flush=True)
