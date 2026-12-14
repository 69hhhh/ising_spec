from weights7 import *
import numpy as np
from scipy.linalg import block_diag
def cfg(h):
    ctx.prec=155
    c=json.loads(Path("tmp/exploration/r7_"+h+".json").read_text())
    rows=[];LL=[]
    for j in species:
        b=mass(j);T=(1+b)**2
        T1=T+2*b*(B(h).cosh()-1)
        pol={i:zend(val(j,i),T1) for i in poles[j]}
        ps=[zend(val(j,i),T1) for i in use[j]]
        for i,q,r0 in zip(use[j],ps,c[str(j)]):
            f,g,e,u1,v=[B(a) for a in r0]
            f*=prod(dist(q,p) for m,p in pol.items() if m!=i)
            if i in pol:f/=4*T1*(1-q)/(1+q)**3*(1-q*q)
            if j!=1:f/=q
            rows.append([float(q),float(f),float(g),float(e),float(u1),float(v)])
        LL.append(np.array([[np.sqrt(1-q*q)/(1-x*q)*np.prod([(x-p)/(1-x*p) for p in map(float,ps[:i])]) if k>=i else 0 for i,q in enumerate(map(float,ps))] for k,x in enumerate(map(float,ps))]))
    return np.array(rows),LL
keys=[(j,i) for j in species for i in use[j]]
var=[1,2,3,0,5,1,2,3,4,6,7,1,2,5,4,6,8,3,4,7,8]
def weight(l,eps=0):
    g=np.pi/30
    sn=lambda i:np.sin(i*g)
    def ref(j):
        t=np.prod([(sn(j)+sn(k))/(sn(j)-sn(k)) for k in [2,10,12] if k!=j and k!=30-j])
        return t*2*np.tan(j*g) if j in (2,12,20) else t
    R=lambda j:ref(j)*np.exp(-l*sn(j)+eps*sn(5*j))
    G,m,k,N,H=np.sqrt([R(20),R(12),R(2),R(2)*R(4),R(12)*R(6)])
    K=np.sqrt(2*np.pi*8/(675*81))/np.pi
    b,c,f=map(float,(u,C,F))
    A=[K*sn(20)*G,-K*sn(12)*m*b*b,sn(2)*m/(np.sqrt(b)*sn(14)*R(8)*G),-8/135,1]
    J=[-K*np.sqrt(b)*sn(24)*m,K*np.sqrt(b)*sn(18)*b*b*H,-1,1,1,1]
    Q=[K*np.sqrt(c)*sn(29)*k,G/k*np.sqrt(c)*sn(21)/sn(12)*A[1],-2*np.sqrt(c)*sn(19)*G*k,-m/k*np.sqrt(c/b)*sn(13)/sn(8),2*np.sqrt(c*b)*sn(11)*m*k,1]
    U=[np.sqrt(f*R(4))*A[2],G/N*np.sqrt(f/c)*sn(22)/sn(13)*Q[3],2*np.sqrt(f*b)*sn(20)*G*m*np.sqrt(R(4)),-2*np.sqrt(f*c)*sn(18)*G*N]
    return np.array([*A,*J,*Q,*U])
def calc(h,l,rat,extra=None):
 data,LL=cfg(h)
 p,f,t,e5,e7,e9=data.T
 sc=np.array([np.sqrt(rat[species.index(j)]) for j,i in keys])
 M=block_diag(*LL)
 a0=f*weight(l)*np.exp(l*t)
 A=sc[:,None]*np.linalg.solve(M,a0[:,None]*np.eye(9)[var])
 x=np.r_[1,np.linalg.lstsq(A[:,1:],-A[:,0],rcond=1e-16)[0]]
 z=A@x
 print('ratio',rat,'norm',np.linalg.norm(z),'x',x)
 J=np.linalg.pinv(A[:,1:],rcond=1e-16)
 q=np.linalg.inv(M)
 err=np.c_[e5*l*(l/6.9)**4,e7*l*(l/6.9)**6,e9*l*(l/6.9)**8,np.full(len(keys),5*l*(l/6.9)**4)]
 a,b=0,0
 for i,N in enumerate(LL):
    b+=len(N)
    print('cost',np.linalg.norm(z[a:b])/sc[a],'cond',np.linalg.cond(N),'coeferr',np.round([np.linalg.norm(q[a:b,a:b]@(N*e[a:b,None])) for e in err.T],8))
    a=b
 print('condA',np.linalg.cond(A))
 print('sens',[(k,round(q,6)) for k,q in zip(keys,(sc*z@np.linalg.inv(M))*(a0*x[var]))])
 print('E9',np.linalg.norm(np.abs(q)@(np.abs(a0)*(np.abs(x[var])+np.r_[0,np.linalg.norm(J,axis=1)][var])*sc*err[:,2])))
 if extra:
    print('E0',a0)
    print('M',np.round(M,7))
if __name__=='__main__':
 for l in [0.,.04]:
    calc('2.6',l,[.01,.15,.52,.32])


