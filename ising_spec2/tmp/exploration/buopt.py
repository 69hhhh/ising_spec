from pathlib import Path
src=Path('tmp/exploration/bulp.py').read_text(encoding='utf-8-sig').split("if __name__")[0]
src=src.replace("n=len(t);K=len(p0)", """global V,p0
    P,K,Lo,Hi=np.loadtxt('data/virial_levels.txt').T
    K=47
    p0=P[:K]
    V=np.stack([Lo,Hi,2.-(P==0)],axis=1)
    n=len(t)""")
src=src.replace('N=n+K+len(ii)+5','N=n+K+len(ii)+8')
src=src.replace("[ (12.","[ (12.").replace("[(12.00,-5,tail2,tail1),(cut,-3,loss,loss*.4)]","[(12.0,-8,tail2,tail1)]")
src=src.replace("np.arange(E0,15,.035)","np.arange(12.9,15,.025)")
src=src.replace("R=np.vstack(rows)", """E=np.r_[np.arange(10.458,15.6,.018),np.arange(15.6,25,.06),np.arange(25,60,.4),100,200]
    for H,off,C,D,k in [(1-G1(E),-6,240,63,1.25),(G1(E)*(1-G2(E)),-4,730,175,1.5)]:
        # b exp(-k*(E-10.5)) + d exp(-k*(E-10.5))*(1-exp(-.3*(E-10.458)))^2
        L0=np.exp(-tmin*1.85+(k-tmin)*(E-10.5))*H
        L1=(1-np.exp(-.3*(E-10.458)))**2
        constr(full(basis(E)*np.repeat(L0,13)[:,None])-J[off]-np.repeat(L1,13)[:,None]*J[off+1])
        costO[off]=C;costO[off+1]=D
    E=np.arange(14.36,24,.013)
    constr(full(basis(E)*np.repeat(np.exp(-tmin*1.85+.5*(E-10.5))*G1(E)*G2(E),13)[:,None])-J[-2])
    costO[-2]=13500
    R=np.vstack(rows)""")
src=src.replace("*.01,.001,.01,.01,.01,1.","*.01,.001,.01,.01,.01,.01,.01,.00001,1.").replace("costO[-5:]*sol[-5:]","costO[-8:]*sol[-8:]").replace("costO[n:-5]@sol[2*n:-5]","costO[n:-8]@sol[2*n:-8]").replace("return w","return w,sol[-8:]")
src=src.replace("grid=np.r_[np.arange(5.22,11,.04),np.arange(11,16,.08),np.arange(16,36,.3),50,110]","grid=np.r_[np.arange(5.22,11,.04),np.arange(11,16,.03),np.arange(16,36,.1),50,110]").replace('basis(grid)),-1.e-6','basis(grid)),-5.e-6')
exec(src)
from stepgate2 import gate
def prepare(c1=14.35,c2=14.15,n2=205,p1=1,p2=1,u=8):
    global G1,G2
    G1,v1,L,N=gate(64,14,8,.12,c1,p1,u)
    G2,v2,L2,N2=gate(n2,14,8,.12,c2,p2,8)
    print(c1,c2,'logs',L,L2,'G1,2',G1([13.9,14.1,14.36]),G2([13.9,14.1,14.36]),flush=True)
    return v1,v2
def run(M,c1,c2,eps=1,**kw):
    v1,v2=prepare(c1,c2,**kw)
    w,params=solve(M,14.65,.5,140,0,eps=eps)
    print(params)
    np.savez('tmp/exploration/op'+str(M)+'_'+str(c1)+'_'+str(c2)+'_'+str(eps),w=w,q=params,v1=v1,v2=v2)
if __name__=='__main__':
    for m in [10.68,10.45]:
        for c1,c2 in [(14.35,14.13),(14.65,14.16),(14.1,14.12)]:
            run(m,c1,c2,.35)

