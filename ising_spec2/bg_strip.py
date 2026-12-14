"""Completion of the angular coverage in bg_aab. Run bg_aab.py first."""
from bg_aab import B,G,r,xy_go,go,arb,check
from bg_ad import go as bd
def main():
    check(arb(.62)>arb(.60) and arb(.79)>arb(.75))
    check((12*r).sin()<arb(.96) and (arb("14.53")*r).sin()<arb(.999))
    check(arb(.01)<arb(".01").sinh() and arb(".89").sinh()<arb(1.02))
    check((arb("2")-B)*(2+B)*arb(".89").cosh()<2*G)
    for kind,fn,modes,t1 in [('XY',xy_go,[0,1,16,17,6,7,22,23],.96),('BD',bd,[0,1,16,17],.999),('mixed',go,list(range(8))+list(range(16,24)),.999)]:
        for mode in modes:
            Y=kind=='XY'
            n,L,H,M=fn(.01,1.02,.60 if Y else .75,t1,0. if Y else 2.4184,
                       (1.191,.895,.655,.115)[(mode//2)%4] if Y else 2.837,
                       mode,180000000,81)
            print(kind,mode,n,H,L,len(M),flush=True)
            check(L==0 and len(M)==0)
    print('PASS')
if __name__=='__main__':main()
