from bg_h2 import *
import try8lp as g
def gateactual(tag=0):
    z=np.load(f'tmp/exploration/bgh2{tag}.npz')
    t=z['t'];x=z['x'];wt=z['w']
    v1,v2=g.sig((19.75,19.65))
    p,k,l,u=levels();l=(l+u)/2e4
    def kern(E,p):
        return (np.exp((9-E[:,None])*t)*np.cos(np.outer(p,x)))@wt
    for P,j in [(16,0),(64,1),(2048,2)]:
        E=np.arange(10.46,26,.01)
        peak=np.max(wt.reshape(8,-1)@np.exp((9-E[:,None]).T*(t[:16,None] if False else 0)) if False else (np.cos(np.outer(np.linspace(0,np.pi,65),np.arange(8)))@wt.reshape(8,-1))@np.exp((9-E[None,:])*t[:16,None]),axis=0)
        def H(E):
            return [1-g.G1(E),g.G1(E)*(1-g.G2(E)),(E>=20.18)*g.G1(E)*g.G2(E)][j]
        L=H(E)*peak
        print('max',P,L.max(),'peak',E[L.argmax()],'2sum (Poisson)')
        # proxy Zp as (1+Z1)^P. exact numeric binning of energies
        A=np.zeros(4001)
        i=np.round(100*l).astype(int);j0=i<=4000
        np.add.at(A,i[j0],(2.-(p==0))[j0])
        U=[A]
        for r in range(4):U.append(np.convolve(U[-1],A)[:4001])
        from math import comb
        proxs=[]
        for power in [1,2,3,4]:
            coeff=np.array([sum((-1)**(power-a)*comb(power,a)*comb(a*P,r+1) for a in range(1,power+1)) for r in range(len(U))],float)
            proxs.append((coeff@U)[1046:2600]/P/power)
        print('integrals',np.array(proxs)@L)
        vals=(proxs[1]+proxs[3])*L
        for e in range(11,26):
            iv=(E>=e)&(E<e+1)
            if vals[iv].sum()>1e-3:print(e,round(vals[iv].sum(),4))
if __name__=='__main__':
    for i in [0,2,6]:gateactual(i)

