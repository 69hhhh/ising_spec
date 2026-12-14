import numpy as np
from scipy.optimize import linprog
import json
m=8.63;a=5.332
u=5.32729*1.618033988
z=np.r_[np.arange(9.11,10.475,.005),np.arange(10.475,13,.008),np.arange(13,20,.04),np.arange(20,50,.15),np.arange(50,120,.4),np.arange(120,500,2)]
E=z[z>=10.475]
def W(x,p):return np.sqrt(x*(.09*p+x/9))
def pol(t,x,X=m):return np.exp(-np.outer(np.asarray(x)-X,t))
def lp(c,M,b,E=None,r=None):
    A=np.c_[M[:,:len(c)-2],-M[:,:len(c)-2],M[:,-2:]]
    cc=np.r_[np.tile(c[:-2],2),c[-2:]]
    AA=None if E is None else np.c_[E,-E,np.zeros((len(E),2))]
    sol=linprog(cc,A_ub=A,b_ub=b,A_eq=AA,b_eq=r,options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9},method='highs-ds')
    if not sol.success:print(sol.message);raise ValueError
    n=len(c)-2
    return sol.x[:n]-sol.x[n:2*n],sol.x[-2:],sol.fun
def test(lo=9.11,hi=10.475,p=1.55,ee=2.3e-19):
    # psi(E)=(1-e^h(A-E))(1-e^h(d1-E))(1-e^h(d2-E))*J
    # psi(B) large in modulus when d2 different, positive or negative. seek absolute.
    for sign in [1,-1]:
     for h in [.125,.2,.35]:
        t=np.arange(.05,3.9-3*h,.05)
        def mat(x):return pol(t,x)*(x*(1-np.exp(h*(a-x)))**2*(1-np.exp(h*(8.54-x))))[:,None]
        c=np.r_[np.exp(t*m)*ee*(1+np.exp(h*a))**2*(1+np.exp(h*8.693)),.00067,.00082]
        M=np.vstack([np.c_[-sign*mat(z),np.tile([-1,0],(len(z),1))],np.c_[sign*mat(E),np.tile([0,-1],(len(E),1))]])
        B=np.arange(8.619,8.6371,.0005)
        s,d,f=lp(c*1.e7,np.r_[M,np.c_[-pol(t,B),np.zeros((len(B),2))]],np.r_[np.zeros(len(M)),-np.ones(len(B))])
        print('d2-B',sign,h,'loss',f*1.e-7/.00265/(1-np.exp(h*(a-m)))**2/h,'tails',d,'norm',abs(s)@np.exp(t*m),flush=True)
def response(amp=3.e-13,h=.15,phi=6,j=3.,ee=2.3e-19,mx=.00067,my=.00075,details=False):
    t=np.arange(.05,2.9,.05)
    Z=pol(t,z)*W(z,4)[:,None]
    L=np.r_[Z,-Z]
    Q=np.tile(1+phi*np.maximum(0,(10.475-z)/1.365)**j,2)
    c=np.r_[np.exp(m*t)*amp,1,1]
    v,wi,_=lp(c,np.c_[L,-Q,0*Q],0*Q,pol(t,[m,a]),[1,0])
    val=lambda x:pol(t,x)@v
    wy=abs(val(E)*W(E,1.55)).max()
    # major shift factors A,d1,d2,B
    t0=np.arange(.05,4.64-4*h,.05)
    def F(x):return pol(t0,x,9.11)*(x*(1-np.exp(h*(a-x)))**2*(1-np.exp(h*(8.63-x)))**2)[:,None]
    M=np.r_[np.c_[-F(z),np.tile([-1,0],(len(z),1))],np.c_[F(E),np.tile([0,-1],(len(E),1))]]
    cost=np.r_[np.exp(9.11*t0)*ee*(1+np.exp(h*a))**2*(1+np.exp(h*8.63))**2,mx,my]
    s,d,fun=lp(cost*1.e6,M,np.r_[-(val(z)*W(z,4))**2,np.zeros(len(E))]*1.e4)
    y=fun*1.e-10
    vn=abs(v)@np.exp(t*m)
    print('res',amp,phi,j,'rsize/hi', '%.2e'%vn,round(wy,6),'major/tri/cyl µ',np.round([1.7e5*np.sqrt(y),405*vn*4e-12,.128e6*wy*np.sqrt(my)],2), 'high',max(abs(s)),flush=True)
if __name__=='__main__':
    test()
    for amp in [4e-13,2e-13,1e-13]:
     for phi in [5,15,45,120]:
        response(amp=amp,phi=phi,j=3.5)

