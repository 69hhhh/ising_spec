from rt2 import *
src=src.replace("232,50,tmin","400,200,tmin").replace('np.arange(12)*np.pi/11','np.arange(16)*np.pi/15').replace(',12)',',16)').replace("np.arange(10.655,M+.52,.075)","np.arange(10.655,M+.52,.065)").replace("max(0.,1.-2.6*(e-M))","max(0.,1.-2.1*(e-M))")
exec(src)
if __name__=='__main__':
 sig((15.75,15.43))
 from try8lp import G1,G2
 for dx,nx in [(.25,9),(.25,11),(.2,12),(.18,11)]:
    for t0 in [1.,1.11]:
        do(12.91,T=np.arange(t0,3.6,.15),nx=nx,dx=dx,eps=.4,cut=15.9,tail=15.36,top=1,save='rt3'+str(t0)+'_'+str(nx)+'_'+str(dx))

