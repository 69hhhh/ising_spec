from vir8tw import tau
from pathlib import Path
from stepgate2 import gate
def levels():
    p0,k0,l0,u0=np.loadtxt('data/virial_levels.txt').T
    p,k,l,u=np.loadtxt('data/vir8_levels.txt').T
    ii=p0>p.max()
    return np.array(sorted(np.c_[np.r_[p,p0[ii]],np.r_[k,k0[ii]],np.r_[l/100,l0[ii]],np.r_[u/100,u0[ii]]],key=lambda v:v[2])).T
def sig(L):
    global G1,G2
    G1,b1,*d=gate(62,14,8,.12,L[0],0,8)
    G2,b2,*d=gate(205,14,8,.12,L[1],0,6)
    print('gate',L,'masks',np.round(G1([12,13,14,15,15.5]),5),np.round(G2([15,15.5,15.75,15.9]),6),flush=True)
    return b1,b2
src=Path("tmp/exploration/vir8try.py").read_text(encoding="utf-8-sig").split("if __name__")[0]
src=src.replace("np.loadtxt('data/virial_levels.txt').T","levels()").replace('np.arange(5.','np.arange(5.')
src=src.replace("cost=eps*np.exp(9*t)*R*.14","tau0,er=tau(t,x);cost=eps*np.exp(9*t)*er*.028")
src=src.replace("val=W","val=-tau0*np.exp(9*t)+W").replace("N=n+K+len(a)+6","N=n+K+len(a)+9").replace("np.zeros(5)","np.zeros(8)").replace(":-6]",":-9]")
src=src.replace("J[-6]","J[-9]").replace("J[-5]","J[-8]").replace("obj[-6:-4]","obj[-9:-7]")
src=src.replace("constr(-full(integral(np.linspace(Mi,M,12))),-1.)","""for e in np.arange(10.655,M+.52,.035):
        constr(-full(integral(e)), -max(0.,1.-2*(e-M)))
    constr(full((3.6e-15*t*np.exp(9*t))[None,:])-J[-7])
    obj[-7]=1.""")
src=src.replace(",-1.e-5)",",-2.e-5)")
src=src[:src.index("    E=np.r_[np.arange(11.")]+"""    E=np.r_[np.arange(10.458,17,.04),np.arange(17,25,.13),np.arange(25,50,.5),95]
    for H,u,b0,d0,s in [(1-G1(E),-6,232,50,1.25),(G1(E)*(1-G2(E)),-4,715,126,1.5)]:
        r=full(basis(E)*np.repeat(H*np.exp((9-10.5)*tmin+(s-tmin)*(E-10.5)),17)[:,None])
        diff=np.repeat((1-np.exp(-.3*(E-10.458)))**2,17)
        constr(r-J[u]-diff[:,None]*J[u+1])
        obj[u:u+2]=np.array([b0,d0])*top
    E=np.arange(cut-.15,cut+2,.024)
    H=G1(E)*G2(E)
    constr(full(basis(E)*np.repeat(H*np.exp((9-10.5)*tmin+(1.75-tmin)*(E-10.5)),17)[:,None])-J[-2])
    obj[-2]=12600*top
"""+src[src.index("    R=np.vstack(rows)"):]
src=src.replace("for sct in [np.sqrt(sc),sc,np.ones(len(sc))]","for sct in [np.ones(len(vec))]").replace('obj[-6:]*sol[-6:]','obj[-9:]*sol[-9:]').replace('obj[-6:-4]','obj[-9:-7]').replace("time_limit':40","time_limit':100")
exec(src)
if __name__=='__main__':
 for c0 in [(15.46,15.37),(15.7,15.49),(15.25,15.26)]:
    sig(c0)
    for dx,nx,dt in [(.2,8,.16),(.28,7,.15)]:
        do(12.91,T=np.arange(1.25,3.51,dt),nx=nx,dx=dx,eps=1,cut=15.9,tail=15.38,top=1,save='tr'+str(c0[0])+'_'+str(nx))

