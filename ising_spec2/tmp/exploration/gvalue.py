from tilt import *
w=np.loadtxt("tmp/exploration/gg5.25.txt")
for E in np.arange(5.24,5.33001,.005):
    a1,b,c=np.polynomial.polynomial.polyval(np.exp(.15*(8.65-E)),w.T)
    y=np.clip(-b/(4*c) if c>0 else -np.sign(b),-1,1)
    v=np.exp(1.25*(8.65-E))*(a1+b*y+c*(2*y*y-1))
    print(E,v,v*np.exp(80*(E-5.25)),y)
print(np.sum(abs(w.flatten())*scale))
