from tilt import *
for z in [5.21,5.24,5.25]:
    w=np.load('tmp/exploration/ttgap'+str(z)+'.npy')
    E=np.linspace(5.03,15,10001); P=np.polynomial.polynomial.polyval(np.exp(.15*(8.65-E)),w.reshape(3,-1).T)
    a,b,c=P; y=np.where(c>0,-b/(4*c),-np.sign(b)).clip(-1,1);L=a+b*y+(2*y**2-1)*c;h=np.argmin(L)
    print(z,L[h],E[h],L[0],np.min(np.exp(1.25*(8.65-E))*L),y[h])
