"""Two-sided energy estimates using the same matrix and tail allowances as m2_plane.tex."""
from verify_plane import getHV,schur,diag,need
from math import floor,ceil
from pathlib import Path
def enclose():
    band=Path('tmp/shell_bands.txt').read_text(encoding='ascii')
    B=[list(map(int,line.split())) for line in band.splitlines()]
    mb=[0,1,2,3,4,5,6,0,1,7,2,3,4,8,5,9,6]
    need(len([z for z in B if z[0]<105400])==len(mb))
    vaclo=-11.00112
    up={}
    low={}
    for p in range(10):
        N,Q=(24,24) if p==0 else (20,24 if p<=4 else 32)
        H,V=getHV(N,p,Q,9)
        # Known starting thresholds, in units of 1/10000.
        ids=([-1] if p==0 else [])+[i for i,j in enumerate(mb) if p==j]
        for k,i in enumerate(ids):
            if i<0:
                l,h=-11.003,-10.992
            else:
                l=B[i][0]/10000-11.003
                h=B[i][1]/10000-10.992
            if i>=0:need(ceil(10000*(diag(H)[0][k]+11.003002))+1==B[i][1])
            c=ceil((h+13.501)*1000)/1000
            need(c>h+13.5009)
            S=schur(N,p,Q,c)
            lo=diag(H-S)[0][k]-.000502
            # Use a lower multiple of S on the complementary space.
            th=floor(1000*(.93*(N+1)-c)/(1.07*(N+1)+13.501-l))/1000
            need(th*(1.07*(N+1)+13.5-l)+.00001<.93*(N+1)-c and .93*(N+1)-c>3.01 and .12<th<.7)
            hi=diag(H-th*S)[0][k]+.000502
            need(lo<c-13.5 and lo<=hi)
            up[i]=min(hi,h)
            low[i]=max(lo,l)
            print('p,k,c,theta,L,U',p,k,c,th,lo,hi,flush=True)
    need(vaclo<=low[-1]<=up[-1]<-10.992)
    for i in range(len(mb)):
        l=max(B[i][0],floor((low[i]-up[-1])*10000)-1)
        h=min(B[i][1],ceil((up[i]-low[-1])*10000)+1)
        need(l<h and B[i][2]==1+(mb[i]!=0))
        print(i,mb[i],B[i][:2],'->',l,h)
        B[i][:2]=[l,h]
    need(B[0][:2]==[53274,53430] and B[7][:2]==[86221,86425])
    Path('tmp/gap_bands.txt').write_text(''.join(f'{l} {h} {n}\n' for l,h,n in B),encoding='ascii')
if __name__=='__main__':enclose()

