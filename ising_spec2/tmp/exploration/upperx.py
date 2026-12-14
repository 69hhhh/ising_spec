from highopt import *
from scipy.optimize import minimize
def one(cc,Q):
    Z=cc.Z;h=len(Z)
    Y=(Z*(Q@Z.reshape(h,-1)).reshape(Z.shape)).sum(0).mean(0)
    y=cc.b*np.exp(.5*cc.pi@np.log(Y*cc.h))
    return np.outer(y,y)*cc.H
def test1(nlev):
    import sev5
    W,g=dataread(nlev)
    sev5.W=W
    a0,P7=calc(W,g)
    for i in [1,2,3,4,5,6]:
        if i<=4:
            V=mp.matrix([mp.fprod(single(i,j) for j in w) for w in W])
        else:
            V=mp.matrix([mp.fprod(4*mp.cos(j*mp.pi/5)*mp.cos((4 if i==5 else 1)*j*mp.pi/30)/(4*mp.cos(mp.pi/5)*mp.cos((4 if i==5 else 1)*mp.pi/30))**j for j in w) for w in W])
        print('Atom',i,1/(cn/(2*np.pi)*F[i]**2/(m*r[i])**4*float(mp.norm(P7*mp.diag(V)*a0))**2)**.5,flush=True)
    Hs=[]
    for c0,j in [(aa,1),(ab,2),(adg,4)]:
        ids=([0,1,2,3] if j!=4 else [0,1,5])
        cc=sub(c0,j,[0,1,2] if j!=4 else ids,a0[:n,:])
        cc=ch3(cc,j,a0,P7,W)
        if j==1:
            cc.p=np.r_[cc.p,0];cc.b=np.r_[cc.b,c0.c[3]*c0.yc[3]]
            cc.pi=np.vstack([cc.pi,w/k])
            cc.H=np.linalg.inv(1/(1-np.outer(cc.p,cc.p)))
        elif j==2:
            cc.p=c0.poles;cc.b=c0.b
            cc.pi=c0.pi;cc.H=c0.H
        else:cc.b[-1]=0
        Q=eval5([cc],100)
        H=one(cc,Q)
        print('coeffs',j,H,flush=True)
        Hs.append(H)
        if j==2:
            for ix in [[0,1],[0,1,2],[0,1,3]]:
                iy=[k for k in range(4) if k not in ix]
                P=np.linalg.inv(H[np.ix_(iy,iy)])
                E=-P@H[np.ix_(iy,ix)]
                print('predict',ix,E,E.sum(1),np.diag(P)**.5)
    H1,H2,H3=Hs
    s=lambda t:np.sin(np.pi*t/30)
    def ev(x):
        pa,pb,pc,dd,lam,rc=x
        u=np.array([pa*np.exp(-lam*s(20)/2),pb*np.exp(-lam*s(12)/2),pc,1])
        v=np.array([pa*np.exp(-lam*s(12)/2),pb*np.exp(-lam*(s(12)+s(6))/2),rc,dd*np.exp(-lam*(s(2)+s(14))/2)])
        z=np.array([pb*np.exp(-lam*(s(2)+s(14))/2),rc*np.exp(-lam*(s(6)+s(12)-s(2)-s(14))/2),0])
        return u@H1@u,v@H2@v,z@H3@z,7.081139*v[0]-4.318626*v[1]+1.337117*v[2]
    print('base',ev([1,1,1,1,0,1]))
    bounds=[(.99,1.0001),(.987,1.0002),(-1.02,1.02),(-1.01,1.01),(0,.348),(0,1.01)]
    def fun(x):return ev(x)[2]
    for lo in [.745,.76,.765,.767,.768]:
        p=minimize(fun,[1,1,1,1,0,1],bounds=bounds,constraints=dict(type='ineq',fun=lambda x:[1-ev(x)[0],1-ev(x)[1],ev(x)[3]-lo]),method='SLSQP',tol=1e-10)
        print(lo,p.x,ev(p.x),p.success)
if __name__=='__main__':test1(int(sys.argv[1]))
