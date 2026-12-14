"""Exact check: Ising chiral residues commute modulo translation.
All coordinates are integers. Input from the local Virasoro certificates."""
import fusion_gram as f
from time import monotonic
import sys
from wick import wick,checksmall

def primary(n,v):
    # Project to ker L_1 along im L_{-1}. Both L operations here include a factor 4.
    down=[v]
    for k in range(1,n):
        down.append(f.L(n-k+1,-1,down[-1]))
    y=down[-1]
    den=1
    for k in reversed(range(1,n)):
        den*=16*k*(2*n-k-1)
        y=[den*u-t for u,t in zip(down[k-1],f.L(n-k,1,y))]
    return y

def verify(cap):
    start=monotonic()
    count=0
    checksmall()
    for a in sorted(f.js):
        if a>cap:break
        for s in sorted(f.js):
            if s<=a:continue
            n=a+s+1
            v,d=wick(a,s+1,f.J(s))
            f.check(d>0 and len(v)==len(f.x(n)) and any(v))
            f.check(not any(primary(n,v)))
            count+=1
            print(a,s,'weight',n,'dim',len(v),'projection zero',round(monotonic()-start,2),flush=True)
    print('verified',count,'pairs')
if __name__=='__main__':
    verify(int(sys.argv[1]) if len(sys.argv)>1 else 23)

