def chol(p):
 return np.array([[np.sqrt(1-q*q)/(1-x*q)*np.prod((x-p[:i])/(1-x*p[:i])) if j>=i else 0. for j,x in enumerate(p)] for i,q in enumerate(p)])
from pinches import *
import sys
from scipy.optimize import minimize
from scipy.special import roots_legendre
m=5.335440830875142
F=F*1.3085582269020455/1.308558
x,w=roots_legendre(350);v=(1+x)*np.pi/2;w*=.5
cos=np.cos(v)
def angle(i,j,k):return round(np.arccos((r[k]**2-r[i]**2-r[j]**2)/2/r[i]/r[j])/g)
def gam(i,j,k,lam):
 i,j,k=sorted([i,j,k]);h=angle(i,j,k)
 return np.sqrt(abs(rat(i,j,h))*np.exp(-lam*r[i]*r[j]*np.sin(g*h)))
def alt1(i,j,h):
 for d in range(1,6):
    for u0 in range(1,31-h):
       c,u=id(r[i]*z(h)+r[d]*z(-u0))
       e,v=id(r[j]-r[d]*z(-u0))
       if c and e and (0<v<=u<h):return c,d,e,u-v
def SS(i,j,t):
 return r[i]**2+r[j]**2+2*r[i]*r[j]*np.cos(g*t)
def angles(i,j):
 out=[]
 for h in range(29,0,-1):
    c=blocks(i,j).get(min(h,30-h),0)
    if c==1 and h!=15 and rat(i,j,h)>0:out.append((h,int(val(np.sqrt(SS(i,j,h))))))
    elif c>1 or h==15 and c:out.append((h,0))
 return out
def pol(q):return (1-np.sqrt(1-q))/(1+np.sqrt(1-q))
chan=[11,12,13,14,22,23,15,24,16,17]
def link(ij,h):
 i,j=divmod(ij,10)
 c,d,e,a=alt1(i,j,h)
 return 10*min(c,e)+max(c,e),a
from scipy.interpolate import CubicSpline
from functools import lru_cache
@lru_cache(None)
def params(ij,limit):
    i,j=divmod(ij,10)
    t=(r[i]+r[j])**2
    t1=t+2*r[i]*r[j]*(np.cosh(limit)-1)
    def multiplier(s):
        if not limit:return 1.,0.
        a=np.sqrt(t1-s);d=np.sqrt(t1-t)
        K=np.arctanh(d/a) if d/a<1-1e-9 else 28
        u=(x+1)*K*.5
        theta=np.arccosh(1+np.maximum(0.,(t1-t-a*a*np.tanh(u)**2)/(2*r[i]*r[j])))
        y=np.sinh(theta)
        H=blocks(i,j)
        delta=-np.pi/2*(sum(H.values())%2)-sum(m0*np.arctan(y/np.sin(g*b)) for b,m0 in H.items())
        return np.exp(-2*K/np.pi*(w@delta)),-K/np.pi*(w@y)*r[i]*r[j]
    return t,t1,multiplier
def trans(ij,limit,L,lam):
    t,t1,a0=params(ij,limit)
    if limit:
        V0=(cos+1)/2
        V=V0*t/t1
        L=CubicSpline(v,L)(np.arccos(2*V-1))+np.log(t/t1)+np.log((1-V0)/(1-V))/2
    def O(q):
        a,b=a0(4*t1*q/(1+q)**2)
        return a*np.sqrt((1+q)/2)*np.exp(.5*((1-q*q)/(1+q*q-2*q*cos))@(w*L)+b*lam)
    return t1,O
def network(nlev,chs,known,free,lam=0.,omit=[7],pr=0,return_data=False,lim={}):
 data=np.load(f'tmp/exploration/Os{nlev}.npz')
 targets={ij:set() for ij in chs}
 index=[0]+[k for k in range(1,9) if k not in omit and k not in known]
 used={}
 for ij in chs:
    i,j=divmod(ij,10)
    for h,k in angles(i,j):
        if k:continue
        ij2,a=link(ij,h)
        if ij2 in chs and (ij,h) not in free and (a or lim.get(ij2,0)):
            targets[ij2].add(a)
            used[ij,h]=ij2,a
        index.append((ij,h))
 for ij in chs:
    for a in sorted(targets[ij]):index.append(('T',ij,a))
 n=len(index)
 def ax(k):return np.eye(n)[index.index(k)]
 def vector(k):return np.zeros(n) if k in omit else ax(k) if k not in known else ax(0)*known[k]
 rows={}
 anchors={};resid={};ags={}
 for ij in chs:
    i,j=divmod(ij,10)
    t=(r[i]+r[j])**2
    L=data[str(ij)]
    t,O=trans(ij,lim.get(ij,0),L,lam)
    points=[];co=[];RA=[]
    for h,k in angles(i,j):
        p=pol(SS(i,j,h)/t)
        if k:R=-vector(k)*np.sqrt(r[i]*r[j])*np.sin(g*h)*gam(i,j,k,lam)*F[k]/(np.pi*m)
        elif (ij,h) not in used:R=ax((ij,h))
        else:
            t0,a=used[ij,h]
            c,d,e,_=alt1(i,j,h)
            R=-2*np.sqrt(r[i]*r[j]*r[c]*r[e])*np.sin(g*h)*gam(i,d,c,lam)*gam(j,d,e,lam)*anchors[t0,a]
            ags[ij,h]=R
            R=ax((ij,h))
        RA.append(R)
        points.append(p);co.append(R*O(p)/(p*4*t*(1-p)/(1+p)**3))
    if i==j:points.append(0);co.append(-8/135*m*r[i]*O(0)*ax(0))
    ps=np.array(points);co=np.array(co)
    resid[ij]=np.array(RA)
    # use basis tails h = kernel combination at target points
    diag=chol(ps)
    rows[ij]=diag@co
    if targets[ij]:
        tt=sorted(targets[ij])
        if 0 in tt and not lim.get(ij,0):tt.remove(0)
        Q=np.array([pol(SS(i,j,b)/t) for b in tt])
        B=chol(Q).T
        E=np.array([ax(('T',ij,b)) for b in tt])
        if len(E):
            rows[ij]=np.vstack([rows[ij],E])
            for b,q,U in zip(tt,Q,B@E):
                anchors[ij,b]=q/O(q)*(U+(1/(q-ps))@co)
        if 0 in targets[ij] and not lim.get(ij,0):anchors[ij,0]=ax(('T',ij,0))
 if used:
    from scipy.linalg import null_space
    K=np.array([ax((ij,h))-R for (ij,h),R in ags.items()])
    D=np.vstack([rows[ij] for ij in chs])
    scale=np.maximum(1.e-15,np.linalg.norm(D,axis=0))
    A=K[:,1:]/scale[1:];b=-K[:,0]
    b=b/np.linalg.norm(A,axis=1)
    A=A/np.linalg.norm(A,axis=1)[:,None]
    V=np.column_stack([np.linalg.lstsq(A,b,rcond=1e-14)[0],null_space(A,rcond=1.e-14)])/scale[1:,None]
    V=np.vstack([np.eye(len(V[0]))[0],V])
    T=D[1:]@V
    Q,R=np.linalg.qr(np.vstack([T[:,1:],(D[:1]@V)[:,1:]]))
    V[:,1:]=V[:,1:]@np.linalg.pinv(R,rcond=1e-14)
    V[:,0]-=V[:,1:]@(np.linalg.lstsq(D@V[:,1:],D@V[:,0],rcond=1.e-14)[0])
    rows={ij:M@V for ij,M in rows.items()}
    resid={ij:M@V for ij,M in resid.items()}
 else:V=np.eye(n)
 def solve(x):
    M=np.vstack([np.sqrt(max(1e-15,t))*rows[ij] for ij,t in zip(chs,x)])
    d=np.r_[1,np.linalg.lstsq(M[:,1:],-M[:,0],rcond=1.e-15)[0]]
    a=np.array([np.linalg.norm(rows[ij]@d)**2 for ij in chs])
    return d,a
 if return_data:return rows,index,V,resid
 def obj(x):
    d,a=solve(x)
    return -x@a,-a
 N=len(chs);x=np.ones(N)/N
 d,a=solve(x);scale=1/(x@a)
 opt=minimize(lambda y:tuple(c*scale for c in obj(y)),x,jac=True,method='SLSQP',bounds=[(1.e-9,1)]*N,constraints={'type':'eq','fun':lambda y:sum(y)-1},tol=1e-10,options={'maxiter':300})
 d,a=solve(opt.x)
 print('cost',round(a@opt.x,5),'top',np.round(opt.x,3),'f',np.round((V@d)[:min([i for i,k in enumerate(index) if type(k)==tuple]+[len(d)])],5),'ok',opt.success)
 if pr:
    print('used',used)
    for ij in chs:print('ij',ij,'cost',round(np.sqrt(a[chs.index(ij)]),4),'res',np.round(resid[ij]@d,6))
 return a@opt.x
if __name__=='__main__':
 nlev=int(sys.argv[1]);fix={1:1.,2:1.}
 for k0 in (7,8):
    for chs in ([11,12,13,14,15],[11,12,13,14,15,16],chan[:9]) if k0==7 else [chan]:
        print('chs',chs)
        for omit in [[7,8] if k0==7 else [8],[]]:
            network(nlev,chs,fix,[],0,omit,1)





