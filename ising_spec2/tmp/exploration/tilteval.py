from tilt4 import *
w=np.load('tmp/exploration/tilt9.36_0.137_32.npy')
E=np.linspace(5.229,80,50001)
a0,b,c=np.polynomial.polynomial.polyval(np.exp(.15*(8.65-E)),w.reshape(3,-1).T)
y=np.where(c>0,-b/(4*c),-np.sign(b)).clip(-1,1);L=a0+b*y+(2*y**2-1)*c
i=(L<0)&(L<np.roll(L,1))&(L<np.roll(L,-1))
print('neg',np.c_[E[i],L[i],y[i]])
Y=np.where(c<0,-b/(4*c),np.sign(b)).clip(-1,1);v=(a0+b*Y+(2*Y*Y-1)*c)*np.exp(-1.25*1.85)
print('envelopes',np.max((v-.0098*np.exp(-2.75*(E-10.5)))[E>10.458]),np.max(((v*H(E))-.00021*np.exp(-2.75*(E-10.5)))[E>10.458]))
for m in [5.32729,5.33617,8.6197,8.6342,9.11,9.32,9.36]:
    print(m,integral(m,.137,32)@w)
print('high table',w.reshape(3,-1))
