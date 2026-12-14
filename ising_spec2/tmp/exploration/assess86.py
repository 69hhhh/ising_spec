from try8lp import *
from choosevir import actual
def see(file='opt86',save=0,d=0):
 z=np.load('tmp/exploration/'+file+'.npz'); w=z['w'].copy()
 w[6]+=d
 w=w.reshape(6,-1)
 t=1.25+np.arange(16)*.15
 k,j,l,u,bd=np.loadtxt('data/vir8_twist.txt').T
 V=(w*np.exp(9*t)).ravel()
 print('axis',max(0.,V@t[j.astype(int)]*3.6e-15),-np.minimum(l*V,u*V).sum()/1e28,.00028*abs(V)@(bd/1e28+3.6e-15*t[j.astype(int)]),abs(V).sum())
 H1,H2=actual(z['v1']),actual(z['v2'])
 E=np.r_[np.arange(5.205,17,.0005),np.arange(17,27,.002),np.arange(27,60,.02),np.arange(60,150,.1),200]
 k=(w@np.exp((9-E)*(t[:,None]-1.25)))
 lo=np.inf;hi=-lo
 for y in np.linspace(0,np.pi,401):
    f=np.cos(y*np.arange(6))@k
    lo=np.minimum(lo,f);hi=np.maximum(hi,f)
 print('pos',lo.min(),hi.max(),E[lo.argmin()])
 def mm(q,l):
    v=np.where(E>=l,q,-1.e20);i=v.argmax()
    print(v[i],E[i])
 mm(hi*np.exp(-1.25*6.30),15.3)
 v=hi*np.exp(-1.25*1.5)
 q=(1-np.exp(-.3*(E-10.458)))**2
 G1,G2=H1(E),H2(E)
 mm((v*(1-G1)-.0000005)/q,10.45801)
 mm((v*G1*(1-G2)*np.exp(.25*(E-10.5))-.0000005)/q,10.45801)
 mm(v*G1*G2*np.exp(.5*(E-10.5)),15.75)
 if save:
    np.savetxt('data/vir8_f.txt',w,fmt='%.18g')
    for i in ['v1','v2']:np.savetxt('data/vir8_'+i+'.txt',z[i],fmt='%.18g')
if __name__=='__main__':see(save=1,d=.00025)


