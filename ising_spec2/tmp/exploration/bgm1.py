from bg_lp import *
import inspect,sys
code=inspect.getsource(run_lp).replace('95.','10.').replace('range(11)','range(1)')
exec(code)
src=src.replace('K=sum(l<=tail*1e4)','K0=sum(l<=tail*1e4)\n    K=min(K0,210)').replace('W[:K]@kernel(c,p[:K])','W[:K0]@kernel((l[:K0]+u[:K0])/2e4,p[:K0])').replace('W[K:]','W[K0:]').replace('l[K:]','l[K0:]')
src=src.replace('np.linspace(-1.,1.,7)','np.linspace(-1.,1.,2)').replace('np.linspace(5.32729,5.33617,11)','np.linspace(5.32729,5.33617,5)').replace('np.arange(18)*np.pi/17','np.arange(10)*np.pi/9').replace(',18)',',10)').replace('.046)','.17)').replace('.045)','.19)').replace('.06)','.21)').replace('.019)','.08)').replace('.01):','.046):').replace('.08)))','.15)))')
src=src.replace('    cost*=eps','    cost*=eps').replace('    def kernel','    from anghyp import est\n    cost=np.exp(9*t)*10**est.ev(x,t)\n    def kernel')
src=src.replace('1.e-5*(er+t','1.e-5*(er+t').replace('    def kernel','    cost*=eps\n    def kernel')
src=src.replace('    for A in np.linspace(5.32729,5.33617,5):','    val=total(5.33544)\n    for A in [5.33544,5.33546,5.33542]:').replace('    obj[-9:-7]=','    obj[-9:-7]=').replace('K=min(K0,210)','K=min(K0,115)').replace('    R=np.vstack','    obj[-9:-7]*=top\n    R=np.vstack')
exec(src)
def run(m,cut,tag,h=.61,eps=1.,e=1.,top=1.,tm=1.03,dt=.16):
    global G1,G2,v1,v2
    v1,v2=sig((cut-h,cut-h-.1))
    from try8lp import G1,G2
    print('PARAM',m,cut,eps,e,top,flush=True)
    do(m,T=tm+np.arange(16)*dt,nx=8,dx=.205,eps=eps,cut=cut,tail=cut-.54,top=top,pos=13.86,save='bgm1'+tag,Ewidth=e)
if False:
 for i,(u,t,e) in enumerate([(1,1,1),(.2,.02,.01),(.2,.02,.05),(.1,.005,.01),(.02,.003,.01),(.05,.1,.03),(.1,.03,.1),(.01,.001,.003)]):
    run(15.14,20.36,str(i),eps=u,e=e,top=t)


if __name__=='__main__':
 for i,(tm,dt) in enumerate([(1.03,.16),(1.35,.16),(1.55,.16),(1.73,.16),(1.9,.16),(1.15,.155),(.93,.16)]):
    print('TM',tm,dt,flush=True)
    run(15.14,20.36,str(i),h=.65,eps=.001,e=.01,top=1.,tm=tm,dt=dt)
