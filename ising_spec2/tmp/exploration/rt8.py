from rt7 import *
src=src.replace('np.arange(14)*np.pi/13','np.arange(15)*np.pi/14').replace(',14)',',15)').replace('np.arange(tail,17,.075),np.arange(17,25,.18)','np.arange(tail,19,.065),np.arange(19,25,.15)').replace('np.arange(10.458,17,.08),np.arange(17,25,.13)','np.arange(10.458,19,.075),np.arange(19,25,.16)').replace('670,125,1.54','670,108,1.54').replace('np.arange(cut-.15','np.arange(cut-.12').replace("14000*top","4200*top").replace("time_limit':70","time_limit':115")
src=src.replace('N=n+K+len(a)+9','N=n+K+1+9').replace('np.zeros(n),W[:K],m,','np.zeros(n),W[:K],1.,').replace('constr(-full(df)-J[n+K:-9])','constr(-full((m@df)[None,:])-J[n+K])').replace('if corr:constr(full(df)-J[n+K:-9])','if corr:constr(full((m@df)[None,:])-J[n+K])')
exec(src)
if __name__=='__main__':
 slope=1.92
 for b0 in [(17.4,17.26,17.98),(17.05,16.89,17.60),(16.67,16.47,17.135)]:
    sig(b0)
    from try8lp import G1,G2
    for t0,b01,d01 in [(1.03,470,189),(.96,750,400)]:
        for dx,nx in [(.205,8)]:
            print('params',b0,t0,dx,flush=True)
            do(12.906,T=np.arange(t0,3.56,.16),nx=nx,dx=dx,eps=.25,cut=b0[2],tail=b0[2]-.56,top=1,pos=13.85,save='rt8_'+str((b0[0],t0,dx)))

