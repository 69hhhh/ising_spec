import numpy as np,sys
from scipy.optimize import linprog
def planes(i0,i1,cut):
    s=lambda t:np.sin(t*np.pi/30)
    gas=[]
    for k in range(i0,i1):
        for j in range(3):
            a=np.load(f'tmp/exploration/d6_{k}_{j}.npz')
            H=a['H'];v=a['V'];p=a['p'];b=a['b']
            coef=H@v/(v@H@v)**.5
            if j==2:
                c=(1/(1-np.outer(p,p)))
                h=np.linalg.inv(c)
                y=np.sqrt(abs(np.diag(H)/np.diag(h)))
                v0=y*v
                d=h@v0;d/=np.sqrt(d@c@d)
                z0=((1-2.404867)/(1+2.404867))**2
                z0=(1-np.sqrt(1-z0))/(1+np.sqrt(1-z0))
                od=d*np.sqrt((p-z0)/(1-p*z0))
                oo=np.sqrt(od@c@od)
                print('odd',oo)
            else:oo=0
            gas.append((j,k,coef,oo))
    def test(lam):
        eq=[]
        for j,k,q,e in gas:
            u=np.zeros(5)
            if j==0:
                u[0]=q[0]*np.exp(-lam*s(20)/2)
                u[1]=q[1]*np.exp(-lam*s(12)/2)
                u[2]=q[2]*np.exp(lam*(s(8)+s(20)/2-s(12)/2))
                u[4]=q[3]
            if j==1:
                u[:4]=q
                u[0]*=np.exp(-lam*s(12)/2)
                u[1]*=np.exp(-lam*(s(12)+s(6))/2)
            if j==2:
                r0=(s(2)+s(14))/2
                u[1]=q[0]*np.exp(-lam*r0)
                u[2]=q[1]*np.exp(-lam*((s(12)+s(6))/2-r0))
                u[3]=q[2]*np.exp(-lam*(s(8)+s(20)/2-r0))
            u[4]-=1+e*.001
            eq.append(u)
        eq=np.array(eq)
        ub=np.array([1.0001,1.0002]);lo=np.array([.992,.987])
        c=linprog([0,0,0,0,1],A_ub=np.c_[eq[:,:4],-np.ones(len(eq))],b_ub=-eq[:,4],bounds=list(zip(lo,ub))+[(None,None)]*3)
        y=-c.ineqlin.marginals
        print(lam,round(c.fun,6),np.round(c.x,5), [(gas[i][:2],round(float(y[i]),4)) for i in np.where(y>1e-6)[0]],'d',np.round(y@eq,5))
    for t in [0,.02,.04,.05,.055,.06,.065,.07,.08,.10,.15,.20,.3,.35]:test(t)
if __name__=='__main__':planes(int(sys.argv[1]),int(sys.argv[2]),0)
