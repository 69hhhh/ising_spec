from transfer import *
from pathlib import Path
PA=5.32728;QA=5.33618;PB=8.6197;QB=8.6342
limits=(8.54,8.693)
def robust(A,b,c,mul=1e5):
    n=len(c)-2
    Z=np.c_[A[:,:n],-A[:,:n],A[:,n:]]
    for tol in (1e-8,1e-7,1e-6):
        res=linprog(np.r_[np.tile(c[:n],2),c[n:]]*1e6,A_ub=Z,b_ub=b*mul,method='highs-ds',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':tol})
        if res.success:
            return (res.x[:n]-res.x[n:2*n])/mul,res.x[n*2:]/mul,res.fun/(mul*1.e6)
    print(res.message);raise RuntimeError
def pack(t,u,M=m):return {str(round(k*40)):format(v*np.exp(M*k),'.21g') for k,v in zip(t,u) if v}
def Z(t,E,h,lo,roots,M=m):
    factor=np.prod([1-np.exp(h*(y-E)) for y in roots],axis=0)
    return (factor*E)[:,None]*pol(t,E,M)
def rbounds(amp,phi,j,n=2):
    t=np.arange(2,118,n)/40
    y=pol(t,z)*W(z,5)[:,None]
    Q=1+phi*((10.475-z).clip(0)/1.365)**j
    c=np.r_[np.exp(m*t)*amp,1,0]
    y=np.r_[y,-y]
    v,wi,_=lp(c,np.c_[y,-np.tile(Q,2),np.zeros(len(y))],np.zeros(len(y)),pol(t,[m,a]),[1,0])
    return t,v
def major(t,u,h=.2,dd=.05,lo=8.54,hi=8.693,W0=4):
    t0=np.arange(.05,4.6-4*h,dd)
    c=np.r_[2.3e-19*np.exp(9.11*t0)*(1+np.exp(h*QA))**2*(1+np.exp(h*QB))*(1+np.exp(h*hi)),.00070,.00086]
    y=(W(z,W0)*(pol(t,z)@u))**2
    mm=[];bb=[]
    for r in [[PA,PA,PB,lo],[QA,QA,QB,hi]]:
        mm.extend([np.c_[-Z(t0,z,h,0,r,9.11),np.tile([-1,0],(len(z),1))],np.c_[Z(t0,E,h,0,r,9.11),np.tile([0,-1],(len(E),1))]])
        bb.extend([-y,np.zeros(len(E))])
    v,d,f=robust(np.vstack(mm),np.concatenate(bb),c,mul=1e4)
    return t0,v,f,d
def case(amp,phi,j,h=.2,n=2,lo=8.54,hi=8.693,W0=4,pr=False):
    t,u=rbounds(amp,phi,j,n)
    s,v,f,d=major(t,u,h,.05,lo,hi,W0)
    size=abs(u)@np.exp(t*m)
    wy=max(abs(pol(t,E)@u)*W(E,1.55))
    A=pol(t,[PA,QA])@u
    D=abs(pol(t,[a])@(t*u))[0]
    B=pol(t,[PB,QB,lo,hi])@u
    loss=[.153*np.sqrt(f),.10*wy*np.sqrt(.00086),405*4e-18*size,.016*D*1.83e-8]
    if pr:print('LP',amp,phi,j,h,n,'A/B',np.round(A,1),np.round(B,3),'L',round(size/1e9,2),'d',d,'loss',np.round(np.array(loss)*1e6,1),'sum',round(sum(loss)*1e6),flush=True)
    return sum(loss),t,u,s,v
if __name__=='__main__':
    for j in [3.5,5.,7.,9.]:
     for phi in [4,9,20]:
        try:case(2.e-13,phi,j,pr=True)
        except (ValueError,RuntimeError):continue

