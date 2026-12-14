from rt3 import *
src=src.replace('10.655,M+.52,.065','11.834,15.80,.065').replace('max(0.,1.-2.1*(e-M))','(1.-slope*(e-M))').replace('np.arange(10.68,c0,.12)','np.arange(11.84,c0,.12)').replace('np.arange(16)*np.pi/15','np.arange(13)*np.pi/12').replace(',16)',',13)').replace('400,200,tmin','280,70,tmin').replace('12600*top','2000*top').replace('715,126,1.5','715,55,1.5').replace("time_limit':100","time_limit':35")
exec(src)
if __name__=='__main__':
 sig((15.70,15.46))
 from try8lp import G1,G2
 for top0,eps0 in [(.1,.15),(.03,.04),(.35,.3)]:
    for t0 in [.96,1.20]:
        for slope in [2.,3.]:
            print('params',top0,eps0,t0,slope,flush=True)
            do(12.906,T=np.arange(t0,3.55,.16),nx=8,dx=.217,eps=eps0,cut=15.9,tail=15.46,top=top0,save='rt5_'+str((top0,t0,slope)))


