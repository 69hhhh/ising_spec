from rt8 import *
from scipy.ndimage import minimum_filter
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
import highspy
def poscut(v,t,x,lower):
    E=np.r_[np.arange(lower,25,.006),np.arange(25,50,.05),np.arange(50,110,.5),160,300]
    ang=np.linspace(0,np.pi,301)
    n=len(np.unique(x))
    w=v.reshape(n,-1);u=t[:w.shape[1]]-t[0]
    iy=np.arange(n)
    a=w@np.exp((9-E)*u[:,None])
    y=np.cos(ang[:,None]*iy)@a
    def f(z):
        co=np.cos(z[1]*iy);p=np.exp((9-z[0])*u)
        a=w@p
        return co@a,np.array([-co@(w@(u*p)),-(iy*np.sin(z[1]*iy))@a])
    i,j=np.nonzero((y==minimum_filter(y,3))&(y<1.1e-5))
    pts=[]
    for k,l in zip(i,j):
        if E[l]>80:E[l]=220.
        opt=minimize(f,[E[l],ang[k]],jac=True,method='L-BFGS-B',bounds=[(lower,350.),(0.,np.pi)],options={'ftol':1e-15,'gtol':1e-12})
        pts.append(opt.x)
    print('min',np.min(y),'cuts',len(pts),flush=True)
    if len(pts):
        E0,z=np.array(pts).T
        return np.exp((9-E0[:,None])*(t-t[0]))*np.cos(z[:,None]*np.repeat(iy,len(u)))
    return np.zeros((0,len(t)))
def run_lp(vec,A,y,n,K,obj,cost,t,x,val,total,save,pos):
    h=highspy.Highs()
    for e,v in [('output_flag',False),('threads',1),('primal_feasibility_tolerance',1.e-7),('dual_feasibility_tolerance',1.e-7),('time_limit',95.),('solver','simplex'),('presolve','off')]:
        h.setOptionValue(e,v)
    h.setOptionValue('small_matrix_value',1.1e-12)
    h.addCols(len(vec),vec*1e5,np.r_[np.zeros(len(vec)-1),-np.inf],np.full(len(vec),np.inf),0,np.array([0]),np.array([],int),np.array([]))
    def add(A,y):
        den=np.maximum(1,np.abs(A).max(1))
        R=csr_matrix(A/den[:,None])
        h.addRows(len(y),np.full(len(y),-np.inf),y*1e3/den,len(R.data),R.indptr,R.indices,R.data)
    add(A,y)
    for j in range(11):
        h.run()
        if not h.getSolution().value_valid:
            print(h.getModelStatus(),flush=True);return
        sol=np.array(h.getSolution().col_value)/1e3
        ww=sol[:n]-sol[n:2*n]
        print(j,h.getModelStatus(),vec@sol,'err',np.max(A@sol-y),'cond',abs(ww)@np.exp(9*t),'costs',ww@val,ww@total(5.332),flush=True)
        print("loss est",obj[-9:]*sol[-9:],cost@(sol[:n]+sol[n:2*n]),obj[n:-9]@sol[2*n:-9],flush=True)
        if save:np.savez('tmp/exploration/'+save,w=ww,sol=sol,t=t,x=x,v1=v1,v2=v2)
        extra=poscut(ww,t,x,pos)
        if not len(extra):return ww
        add(np.c_[-extra,extra,np.zeros((len(extra),len(vec)-2*n))],np.full(len(extra),-3.1e-5))
    return ww
src=src[:src.index('    den=np.maximum(1,np.abs(A)')]+'''    return run_lp(vec,A,y,n,K,obj,cost,t,x,val,total,save,pos)
'''
src=src.replace('tau0,er=tau(t,x);cost=eps*np.exp(9*t)*er*.028','''lo,hi,er=np.loadtxt('data/by_twist.txt').T[2:]/1e30
    tau0=(lo+hi)*.5;cost=np.exp(9*t)*((hi-lo)*.5+.00015*(er+t*3.6e-15)+20*er**2)''')
src=src.replace('for r in [-1.,-.5,.5,1.]','for r in np.linspace(-1.,1.,7)').replace('np.linspace(5.32729,5.33617,7)','np.linspace(5.32729,5.33617,11)').replace('11.834,14.2,.08','11.832,14.2,.036').replace('np.arange(11.84,c0,.12)','np.arange(10.648,c0,.08)').replace('670,108,1.54','667,118,1.54').replace('np.arange(cut-.12,cut+2,.024)','np.arange(cut-.15,cut+2,.019)').replace('4200*top','27000*top').replace('1.93-tmin','1.865-tmin').replace('np.arange(15)*np.pi/14','np.arange(18)*np.pi/17').replace(',15)',',18)').replace('np.arange(10.458,19,.075)','np.arange(10.458,19,.058)')
src=src.replace('(2,gs,[6,8,12,14])','(2,gs,[6,8,12,14]),(2,C,[1,3,9,11,11,13])')
src=src.replace('1.865-tmin','1.865-tmin').replace('np.arange(22,40,.8),75','np.arange(22,40,.8),65,150,300').replace('np.arange(cut-.15','np.arange(cut-.17').replace('27000*top','33000*top').replace('np.arange(19,25,.16),np.arange(25,50,.5),95','np.arange(19,25,.16),np.arange(25,50,.5),95').replace('np.arange(25,50,.8),95','np.arange(25,50,.8),95,250')
src=src.replace('1.865-tmin','1.865-tmin').replace('E=np.arange(cut-.17','E=np.arange(cut-.18').replace('33000*top','26500*top').replace('np.arange(11.832,14.2,.036)','np.arange(12.58,12.95,.02)').replace('-(1.-slope*(e-M))','-1. if e<12.91 else 0.').replace('eps=1.','eps=1.')
exec(src)
slope=1.98
b01,d01=485,233
def opt(cut,h1,h2,tag):
    global G1,G2,v1,v2
    v1,v2=sig((h1,h2))
    from try8lp import G1,G2
    do(12.905,T=1.03+np.arange(16)*.16,nx=8,dx=.205,eps=1.,cut=cut,tail=cut-.54,top=1,pos=13.86,save='by'+tag)
if __name__=='__main__':
    opt(18.07,17.46,17.4,'d1')
    opt(18.07,17.33,17.41,'d2')
    opt(18.07,17.28,17.31,'d3')




