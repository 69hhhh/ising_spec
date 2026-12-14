"""Verify every required spin-field block by the primary Ward identity.
Uses no closed formula for the spin-field matrix as a theorem.
"""
import sys
from mass_matrix import f,check,fac,Mat,row,y,time
from functools import cache
@cache
def move(name,j,k):
    src=f.cl.states(name,j)
    dst={v:i for i,v in enumerate(f.cl.states(name,j+k))}
    m=Mat(len(dst),len(src))
    for i,v in enumerate(src):
        for t,a in f.cl.move(name,k,v):
            m[dst[t],i]=a
    return m
def audit(n):
    D=1<<(4*n+8)
    st=time.monotonic()
    seen={}
    for a in range(n):
        raw=[row(n,t) for t in y(a)]
        ptr=0
        for m in range(n,-1,-1):
            h=len(f.x(m))
            X=Mat(len(raw),h,[u for r in raw for u in r[ptr:ptr+h]])
            seen[a,m]=X
            ptr+=h
        if a>2:
            for m in range(n+1):del seen[a-3,m]
        check(len(raw[0])==ptr)
        u=f.cl.vir("R",(1,)*a)
        check(seen[a,0]*(4**a*fac(a))==Mat([[u.get(t,0)*D] for t in y(a)]))
        for m in range(n):
            for k in (1,2):
                if k+m>n:continue
                x=seen[a,m+k]*move('NS',m,k)*4
                z=seen[a,m]*(-16*(a-m)-1+k)
                if a>=k:z+=move('R',a-k,k)*seen[a-k,m]*4
                check(x==z)
        if a%4==3:print("Ward rows up to",a,round(time.monotonic()-st,2),flush=True)
    print("PASS. All spin blocks up to NS",n,"R",n-1)
if __name__=='__main__':audit(int(sys.argv[1]))

