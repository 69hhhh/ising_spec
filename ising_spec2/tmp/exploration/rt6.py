from rt5 import *
src=src.replace('280,70,tmin','b01,d01,tmin').replace('2000*top','15000*top').replace('715,55,1.5','670,125,1.54').replace('np.arange(13)*np.pi/12','np.arange(15)*np.pi/14').replace(',13)',',15)').replace('np.arange(pos,16,.065)','np.arange(pos,16,.08)').replace('np.linspace(5.32729,5.33617,4)','np.linspace(5.32729,5.33617,7)').replace('time_limit\':35','time_limit\':70')
src=src.replace('np.repeat((1-np.exp(-.3*(E-10.458)))**2,15)','np.repeat((1-np.exp(-.3*(E-10.458)))**2,15)').replace("src","src")
exec(src)
if __name__=='__main__':
 slope=2.
 for b0 in [(15.8,15.37),(16.1,15.32)]:
    sig(b0)
    from try8lp import G1,G2
    for t0,b01,d01 in [(.96,635,337),(1.08,360,117),(.86,1350,965)]:
        for pos0 in [13.85,10.42]:
            print('params',b0,t0,pos0,flush=True)
            do(12.906,T=np.arange(t0,3.57,.151),nx=8,dx=.225,eps=.43,cut=15.9,tail=15.46,top=1,pos=pos0,save='rt6_'+str((b0[0],t0,pos0)))

