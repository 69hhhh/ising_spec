import numpy as np
from scipy.optimize import linprog
def solve(x,z,penalty,M,zeros=[],w=1,dt=.05,maxt=5,wt=0,measure=1):
    t=np.arange(.05,maxt+.001,dt)
    y=np.exp(-np.outer(z-x,t))
    y*=np.atleast_1d(w)[:,None]
    T=np.exp(-np.outer(np.r_[x,zeros]-x,t))
    A=np.r_[y,-y]
    P=penalty*np.exp(x*t)
    I=np.c_[A,-A,-np.ones(len(A))]
    c=np.r_[P,P,M]
    S=np.c_[T,-T,np.zeros(len(T))]
    clip=P<5
    C=np.r_[clip,clip,True]
    r=linprog(c[C]*100,A_ub=I[:,C],b_ub=np.zeros(len(A)),A_eq=S[:,C],b_eq=np.r_[1,np.zeros(len(zeros))],method='highs-ds',options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-9})
    if not r.success:return None
    v=np.zeros(len(C));v[C]=r.x
    u=v[:len(t)]-v[len(t):-1]
    return max(abs(y@u)),sum(abs(u)*np.exp(x*t)),t,u
if __name__=='__main__':
 for k in [0,3,5,8]:
    x,b,c0,c=np.hypot([5.33,8.63,9.11,10.56],k)
    print(k,x,b,c0,c)
    z=np.r_[np.arange(c,17,.013),np.arange(17,40,.05),np.arange(40,200,.3),np.arange(200,500,1)]
    for typ in [1,2]:
        print('A' if typ==1 else 'B')
        for l in range(4,25,4):
            s=solve(x if typ==1 else b,z,10.**-l,1,zeros=[x] if typ==2 else [b],dt=.05,maxt=6,w=z/10)
            if s:
                err,size,t,u=s
                print(l,'err %.2g size %.2g'%(err,size))

