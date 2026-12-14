from try8lp import *
src=src.replace('232,50,1.25','232,50,tmin').replace("max(0.,1.-2*(e-M))","max(0.,1.-2.6*(e-M))").replace('np.arange(17)*np.pi/16','np.arange(12)*np.pi/11').replace(',17)',',12)').replace('17,.04','17,.08').replace('np.arange(10.655,M+.52,.035)','np.arange(10.655,M+.52,.075)')
exec(src)
if __name__=='__main__':
 sig((15.74,15.43))
 from try8lp import G1,G2
 for t0 in [.85,.95,1.05,1.16]:
    do(12.91,T=np.arange(t0,3.55,.2),nx=8,dx=.2,eps=.5,cut=15.9,tail=15.34,top=.3,save='rt2'+str(t0))


