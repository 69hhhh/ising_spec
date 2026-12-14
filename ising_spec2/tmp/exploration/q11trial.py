from mass_matrix import columns, f, fac
from math import lcm
from two_bands import *
from time import monotonic
start=monotonic()
def trial(col):
    words,W,d=columns(40)
    dz=lcm(*d)
    v=[sum(y*x*(dz//b) for x,y,b in zip(row,col,d)) for row in zip(*W)]
    a,b=f.resid(11,40,v)
    print("resid finished",monotonic()-start,flush=True)
    z=f.climb(40,51,v)
    e=f.climb(40,51,W[0])
    Y=[e,z,a];den=[d[0]*4**11,dz*4**11,dz*b]
    g=Mat(3,3);n=51
    for k in range(n+1):
        if f.x(n-k):
            F=Mat(Y)*((fac(n)//fac(k))*4**(n-k))
            g+=F*F.transpose()
        if k<n:Y=[f.L(n-k,-1,u) for u in Y]
    def get(i,j):return g[i,j]*den[0]**2/(g[0,0]*den[i]*den[j])
    N=get(1,1)
    u=Mat([[x] for x in col])
    check(N==(u.transpose()*G*u)[0,0])
    t11=G[0,ww.index((11,))]/dec('.944')
    r11=dec('-.00004324')
    z=get(1,2)/N/t11
    dist=get(2,2)/N/t11**2-2*r11*z+r11**2
    print('norm',float(N),'center',float(z),'std',float(dist)**.5,flush=True)
    return z,dist
if __name__=='__main__':
    vec=json.loads(Path('data/bands.json').read_text())
    for i in [3,2,1]:
        u,v=trial(vec[i])
        Path(f'tmp/q11_{i}.json').write_text(json.dumps([str(u),str(v)]))
