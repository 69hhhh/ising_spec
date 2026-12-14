from verify_plane import *
from pathlib import Path
from math import floor,ceil
from functools import lru_cache
import plane,inspect
src=inspect.getsource(plane.polys).replace('n<=300','n<=620')
exec(inspect.getsource(plane.coeffs).replace('abs(f))<5','abs(f))<7'),plane.__dict__)
exec(src.replace('0)) < 2','0)) < 3'),plane.__dict__)
exec(inspect.getsource(plane.gram).replace('max()<200','max()<400'),plane.__dict__)
V0=np.loadtxt('../ising_spec1/tmp/gap_bands.txt',dtype=int)
p0=[0,1,2,3,4,5,6,0,1,7,2,3,4,8,5,9,6,0,1,2,0,3,7,2,10,1,4,4,3,5,8,0,2]
def get():
    out=[]
    for p in range(21):
        N=24 if p==0 else 22
        Q=24 if p<=2 else 34 if p<=12 else 42
        H,V=getHV(N,p,Q,9)
        e=diag(H)[0]
        s=schur(N,p,Q,18.3)
        lo=np.minimum(diag(H-s)[0]+10.9945,15.793)
        hi=e+11.001123
        # generate optional better data
        th=.075
        upper=diag(H-th*s)[0]+11.00164
        hi=np.minimum(hi,upper)
        j=int(p==0)
        for k in range(j,len(e)):
            z=max(lo[k],float(np.sort(np.diag(H))[k])*.93-2.51)
            out.append([p,k,floor(z*10000)-1,ceil(hi[k]*10000)+1])
        print(p,len(H),lo[j:j+4],hi[j:j+4],flush=True)
    np.savetxt('tmp/exploration/bu.txt',out,fmt='%d')
if __name__=='__main__': get()


