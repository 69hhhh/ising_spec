from ests import *
def coeff(c0=ab):
 cc=sub(c0,2,[0,1,2]);o,Q=opt2([cc],0,220);O=outer(cc,Q)
 tests=[(a,35) for a in [5,8,10,12,15,17,19,21,24,28,32,36,42]]+[(24,18)]
 A=lin(cc,O,2,tests);B=A[:3];H=np.linalg.inv(B@B.T)
 C=A[3:]@B.T@H
 err=np.linalg.norm(A[3:]-C@B,axis=1)
 from math import factorial as f,comb
 for ix,((a,b),row) in enumerate(zip(tests,C)):
    c=a+b+1;eta=.81
    cost=eta**2*(b+1)**2*comb(2*b+2,b+1)/(48*(1-eta)*2**(2*b+3))
    D=f(c)/f(a)*2**(b+1)*np.sqrt(f(2*a)/f(2*c))
    m0=2/eta*D*np.sqrt((1+cost/a)*(1+cost/c))
    err0=.001+m0*.042*.149+.0125*sum(row)
    lb=sum(row)-err0
    lim=1e4
    for tt in np.linspace(0,.2,201):
        ra=1.0001*np.exp(-.47552*tt);rb=.986*np.exp(-.76938*tt)
        val=(lb-ra*row[0]-rb*row[1]-.85*err[ix])/row[2]
        val2=(lb-.85*err[ix])/row[2]-(row[0]/row[2])**1
        w=val*np.exp(-.168*tt)-.252*(.986*np.exp(-.601*tt)-1)
        if w<lim:lim=w;pair=[ra,rb,tt]
    print(a,b,'M',round(m0,3),'pred',round(sum(row),4),np.round(row,3), 'err',round(err[ix],6),'LB',round(lim,4),np.round(pair,4))
if __name__=='__main__':coeff()
