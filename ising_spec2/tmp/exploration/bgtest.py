from frees8 import *
import scipy.linalg as sla
D=675*81/8
sn=lambda h:np.sin(g*h)
K=np.sqrt(2*np.pi/D)/np.pi
def pars(lam):
 S=lambda j:rat(1,1,j)*np.exp(-lam*sn(j))
 k,g0,m0=[np.sqrt(S(h)) for h in [2,20,12]]
 H=m0*np.sqrt(S(6));P=k*np.sqrt(S(14));a=S(8)*g0*k/m0
 NN=k*np.sqrt(S(4));N=k**2*np.sqrt(S(14))/g0
 c20=S(8)*g0**2/m0;c14=P*S(8)*g0/m0;c8=-NN*a*S(8)/S(4)/m0
 return k,g0,m0,H,P,a,NN,N,c20,c14,c8
def vec(lam,SIGN=1):
 k,G,M,H,P,X,L,N,t,y,z=pars(lam)
 # T/(2pi a^2) angular residues 
 c,A,b,C,d,v,u,w,h,T,f,q0,q1,q2,q3=np.eye(15)
 A=A*K/2;b=b*K*r[2]**2/2
 return {
 11:{20:-G*A,12:M*b,2:-k*C,-1:-8/135*c,8:v},
 12:{24:M*A,18:-H*b,14:X*C,8:-P*d,4:u,2:w,10:q0,0:q1},
 13:{29:-k*A,21:G*M/k*b,19:G*k*v,13:M*P/k*d,11:-M*k*u,7:h,3:-L*f},
 15:{28:-L*C,22:G*M*P/k/L*d,20:-G*M*L/k*w,18:G*L*h,4:T},
 26:{29:-N*b,25:H/N*X*C,23:H*N*q0,21:t/N*H*M*q1,19:-N*t*z*f,13:SIGN*N*y*z/P*T,15:q2,7:q3}}
def testmat(ij,lim,V,lam,add={}):
 i,j=divmod(ij,10)
 t,O=trans(ij,lim,data[str(ij)],lam)
 hs={h:1 for h,k in angles(i,j)}
 if ij==26:hs.update({19:2,13:2});del hs[3]
 hs.update(add)
 pp={d:pol(SS(i,j,d)/t) for d in hs}
 qs=[];U=[]
 for h,w in V.items():
    q=pol(SS(i,j,h)/t) if h>=0 else 0.
    qs.append(q); l=hs.get(h,0)
    coef=O(q)/(1 if i==j else q)/np.sqrt(r[i]*r[j])
    for d,v in pp.items():
        if d!=h:coef*=((q-v)/(1-v*q))**hs[d]
    if l:coef*=(-2*r[i]*r[j]*sn(h)/(4*t*(1-q)/(1+q)**3*(1-q*q)))**l
    U.append(w*coef)
 return np.linalg.solve(chol(np.array(qs)).T,U)
def solve(la,lim=[3]*5,sel=[29,25,23,21,19,13],sign=1,pr=False,drop=[],fix=[1,2]):
 V=vec(la,sign)
 V[26]={i:z for i,z in V[26].items() if i in sel}
 for h in drop:del V[h[0]][h[1]]
 mats=[testmat(ij,L,v,la) for (ij,v),L in zip(V.items(),lim)]
 Z=np.vstack(mats)
 use=[i for i in range(1,Z.shape[1]) if i not in fix and max(abs(Z[:,i]))>0]
 E=np.zeros(Z.shape[1]);E[:3]=[1,.9717,.1936];E[use]=0
 scale=np.linalg.norm(Z[:,use],axis=0)
 def sol(x):
    A=np.vstack([np.sqrt(abs(a))*f for a,f in zip(x,mats)])
    c=E.copy()
    c[use]=np.linalg.lstsq(A[:,use]/scale,-A@E,rcond=1e-15)[0]/scale
    return c,np.array([np.linalg.norm(z@c)**2 for z in mats])
 def obj(x):
    c,a=sol(x)
    return -x@a,-a
 n=len(mats)
 x=np.ones(n)/n
 opt=minimize(obj,x,jac=True,method='SLSQP',bounds=[(1.e-13,1)]*n,constraints={'type':'eq','fun':lambda y:sum(y)-1},tol=1e-10,options={'maxiter':300})
 c,a=sol(opt.x)
 print(la,lim[-1],round(np.sqrt(-opt.fun),6),np.round(opt.x,3),np.round(c[1:5],6), 'rel',np.round(c[9:11],7),opt.success)
 if pr:
    print(c,np.sqrt(a))
    for ij,z in V.items():print(ij,[(h,round(v@c,7)) for h,v in z.items()])
 return -opt.fun
if __name__=='__main__':
 for la in [0,.01,.04]:
    for si in [1,-1]:
        for l in [1.4,2.3,3.]:
            solve(la,[2.6]*4+[l],sign=si,pr=l==2.3)
