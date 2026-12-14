from err7 import *
from upperx import one
from scipy.optimize import minimize
def test(load0=None):
    import sev5
    if load0 is None:
        a0=makeCov(W,G7)[0]
        P7=mp.cholesky(G7)**-1
        mw=W
    else:
        from highopt import dataread,calc
        mw,g=dataread(load0);a0,P7=calc(mw,g)
    print('size',len(mw),flush=True)
    Hs=[];set0=[]
    for c0,j in [(aa,1),(ab,2),(adg,4)]:
        ids=[0,1,2,5] if j==4 else [0,1,2]
        cc=sub(c0,j,ids,a0[:n,:])
        if load0 is None: cc=ch2(cc,j,a0,P7)
        else:
            from highopt import ch3
            sev5.W=mw;cc=ch3(cc,j,a0,P7,mw)
        if j==1:
            cc.p=np.r_[cc.p,0];cc.b=np.r_[cc.b,c0.c[3]*c0.yc[3]]
            cc.pi=np.vstack([cc.pi,w/k])
            cc.H=np.linalg.inv(1/(1-np.outer(cc.p,cc.p)))
        elif j==2:
            cc.p=c0.poles;cc.b=c0.b.copy()
            cc.pi=c0.pi;cc.H=c0.H
        else:cc.b[-1]=0
        set0.append(cc)
        Q=eval5([cc],100)
        H=one(cc,Q)
        print('coeffs',j,H,'rows',H.sum(0),flush=True)
        Hs.append(H)
    H1,H2,H3=Hs
    s=lambda t:np.sin(np.pi*t/30)
    def ev(x):
        pa,pb,pc,dd,lam,rc=x
        u=np.array([pa*np.exp(-lam*s(20)/2),pb*np.exp(-lam*s(12)/2),pc,1])
        v=np.array([pa*np.exp(-lam*s(12)/2),pb*np.exp(-lam*(s(12)+s(6))/2),rc,dd])
        q=lam*(s(2)+s(14))/2
        z=np.array([pb*np.exp(-q),rc*np.exp(-lam*(s(6)+s(12))/2+q),dd*np.exp(-lam*(s(8)+s(20)/2)+q),0])
        # h_ABC = S_8 h_AAA/h_AAB * h_AAC 
        u[2]=rc*np.exp(lam*(s(8)+s(20)/2-s(12)/2))
        return u@H1@u,v@H2@v,z@H3@z,7.081139*v[0]-4.318626*v[1]+1.337117*v[2],u,v,z
    print('base',ev([1,1,1,1,0,1]))
    bounds=[(.99,1.0001),(.987,1.0002),(-1.02,1.02),(-1.01,1.01),(0,.348),(0,1.01)]
    def fun(x):return ev(x)[2]
    Qs=[[h] for h in Hs];lo=3.94
    x0=np.array([1.,1.,1.,1.,0.,1.])
    def constr(x):
        u,v,z=ev(x)[4:]
        return np.r_[ev(x)[3]-lo,[1.014-u@M@u for M in Qs[0]],[1.014-v@M@v for M in Qs[1]]]
    def fn(x):return max(ev(x)[6]@M@ev(x)[6] for M in Qs[2])
    for k1 in range(7):
        p=minimize(fn,x0,bounds=bounds,constraints=dict(type='ineq',fun=constr),method='SLSQP',tol=1e-9)
        print('min',k1,p.x,p.fun,constr(p.x),p.success,flush=True)
        x0=p.x
        for i,c0 in enumerate(set0):
            cc=copy.copy(c0)
            cc.b=c0.b*ev(x0)[4+i]
            Q=eval5([cc],260)
            Qs[i].append(one(c0,Q))
            np.savez("tmp/exploration/d6_%d_%d.npz"%(k1,i),Q=Q,H=one(c0,Q),V=ev(x0)[4+i],b=c0.b,p=c0.p,K=c0.H)
    return Qs
if __name__=='__main__':test()

