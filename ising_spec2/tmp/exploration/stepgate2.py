from tilt import *
from scipy.special import roots_jacobi, eval_jacobi,roots_legendre
from scipy.integrate import cumulative_trapezoid
import scipy.linalg as sla
def gate(n=22,a=12,b=7,dt=.17,cut=10.1,pen=1,power=2):
    x,w=roots_jacobi(350,b,a)
    grid=(x+1)/2
    E=5.229-np.log(grid)/dt
    T=eval_jacobi(np.arange(n+1)[:,None],b,a,x)
    T/=np.sqrt((T*T)@w)[:,None]
    score=(E-cut)**power+pen*(E>=14.55)
    val,v=sla.eigh((T*(w*score))@T.T)
    v=v[:,0]/np.sqrt((eval_jacobi(np.arange(n+1)[:,None],b,a,x)**2)@w)
    j=np.linspace(0,1,4001)
    f=v@eval_jacobi(np.arange(n+1)[:,None],b,a,2*j-1)
    Y=cumulative_trapezoid(j**a*(1-j)**b*f*f,j,initial=0)
    H=lambda E:np.interp(np.exp(-dt*(np.array(E)-5.229)),j,Y/Y[-1])
    z=np.exp(dt*5.229)
    c=z**(a+1)*(1+z)**b*(abs(v)@abs(eval_jacobi(np.arange(n+1),b,a,-2*z-1)))**2/Y[-1]
    return H,v,np.log(c),2*n+a+b+1
def test(n=22,a=12,b=7,dt=.17,cut=10.1,pen=1,power=2,P0=32,q=.137):
    H,v,L,N=gate(n,a,b,dt,cut,pen,power)
    def H2(E):
        X=np.minimum(np.exp(-q*(E-5.229)),1.)
        return H(E)*np.prod([betainc(3*P,3*P+1,X) for P in P0*2**np.arange(5)],axis=0)
    V=np.array(FC,float).reshape(-1)
    p=np.linspace(0,10,2001)
    def I(m):
        E=np.hypot(p,m)
        return 2*np.trapezoid((kernel(E,p)@V)*H2(E),p)
    sums=[I(m) for m in [5.33617,8.6342,9.34]]
    print(round(L,2),N,np.round(H([9.5,9.8,10,10.2,10.458,10.7,11,12]),4),np.round(sums,4),round(sum(sums)-1722.498-.04-.084-.01,5))
if __name__=='__main__':
    for n in [20,22,24]:
        for cut in [9.93,10,10.1,10.2]:
            test(n=n,cut=cut,pen=5)


