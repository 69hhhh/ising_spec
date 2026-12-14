from ests import *
def coeff(c0=ab):
 cc=sub(c0,2,[0,1,2]);o,Q=opt2([cc],0,220);O=outer(cc,Q)
 tests=[(a,b) for b in [9,13,17,19,23,29,35] for a in range(b-1,b+5)]
 A=lin(cc,O,2,tests);B=A[:3];H=np.linalg.inv(B@B.T)
 C=A[3:]@B.T@H
 err=np.linalg.norm(A[3:]-C@B,axis=1)
 from math import factorial as f,comb
 for ix,((a,b),row) in enumerate(zip(tests,C)):
    c=a+b+1;eta=.81
    cost=eta**2*(b+1)**2*comb(2*b+2,b+1)/(48*(1-eta)*2**(2*b+3))
    D=f(c)/f(a)*2**(b+1)*np.sqrt(f(2*a)/f(2*c))
    cost=(b+1)**1.5*.044; m0=1.25*D*np.sqrt((1+cost/a)*(1+cost/c))
    err0=.001+m0*.041*.146+.0125*sum(row)
    lb=sum(row)-err0
    lim=1e4
    for tt in np.linspace(0,.35,351):
        ra=1.0001*np.exp(-.47552*tt);rb=.987*np.exp(-.76938*tt)
        val=(lb-ra*row[0]-rb*row[1]-.85*err[ix])/row[2]
        val2=(lb-.85*err[ix])/row[2]-(row[0]/row[2])**1
        w=val*np.exp(-.168*tt)-.252*(.987*np.exp(-.601*tt)-1)
        if w<lim:lim=w;pair=[ra,rb,tt]
    print(a,b,'M',round(m0,3),'pred',round(sum(row),4),np.round(row,3), 'err',round(err[ix],6),'LB',round(lim,4),np.round(pair,4))
if __name__=='__main__':coeff()

