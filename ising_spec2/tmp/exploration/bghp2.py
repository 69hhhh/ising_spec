from bgtest import *
import flint as ff
from flint import arb as a,arb_mat as mat
ff.ctx.prec=440
data0=np.load("tmp/exploration/bgwt.npz")
pi=a.pi()
g0=pi/30
sin=lambda h:(h*g0).sin()
def mass(i,n=1):
 b=2*(n*6*g0).cos()
 return [0,a(1),b,2*(n*g0).cos(),2*b*(7*n*g0).cos(),1+2*(n*2*g0).cos(),2*b*(n*g0).cos()][i]
def getc(la,SIGN=1):
 b=mass(2)
 def S(j):
    return np.prod([(sin(j)+sin(h))/(sin(j)-sin(h)) for h in [2,10,12] if j not in (h,30-h)])*(2*(j*g0).tan() if j in (2,12,20) else 1)*(-la*sin(j)).exp()
 k,G,M=[S(j).sqrt() for j in (2,20,12)]
 H=M*S(6).sqrt(); P=k*S(14).sqrt(); X=S(8)*G*k/M
 L=k*S(4).sqrt();N=k**2*S(14).sqrt()/G
 t=S(8)*G**2/M;y=P*S(8)*G/M;z=-L*X*S(8)/S(4)/M
 K=(2*pi/a(D)).sqrt()/pi
 A=K/2;b=b*b*A
 return {
 11:{20:(1,-G*A),12:(2,M*b),2:(3,-k),-1:(0,-a(8)/135),8:(5,1)},
 12:{24:(1,M*A),18:(2,-H*b),14:(3,X),8:(4,-P),4:(6,1),2:(7,1),10:(11,1),0:(12,1)},
 13:{29:(1,-k*A),21:(2,G*M/k*b),19:(5,G*k),13:(4,M*P/k),11:(6,-M*k),7:(8,1),3:(10,-L)},
 15:{28:(3,-L),22:(4,G*M*P/k/L),20:(7,-G*M*L/k),18:(8,G*L),4:(9,1)},
 26:{29:(2,-N*b),25:(3,H/N*X),23:(11,H*N),21:(12,t/N*H*M),19:(10,-N*t*z),13:(9,SIGN*N*y*z/P)}}
def phase(ij,lim,n=24):
 i,j=divmod(ij,10);b=mass(i)*mass(j)
 H=(a(str(lim))/2).sinh();d=2*H*b.sqrt();T=(mass(i)+mass(j))**2
 blocks0=blocks(i,j)
 nodes=[a.legendre_p_root(n,k,True) for k in range(n)]
 Q=[0]+[pi/(2*2**k) for k in reversed(range(10))]
 tab=[]
 for left,right in zip(Q,Q[1:]):
    for xx,wt in nodes:
        t=(right+left+(right-left)*xx)/2
        v0=t.sin()
        u=H*v0;sh=2*u*(1+u*u).sqrt()
        f=pi/2*(sum(blocks0.values())%2)+sum(y*(sh/sin(s)).atan() for s,y in blocks0.items())
        fac=d*v0*(right-left)*wt/pi
        tab.append((v0**2*d**2,(fac*f).mid(),(-fac*b*sh/2).mid()))
 return tab
@lru_cache(None)
def fast(ij,lim,keys):
 i,j=divmod(ij,10);b=mass(i)*mass(j)
 T=(mass(i)+mass(j))**2
 t=T+2*b*(a(str(lim)).cosh()-1)
 def ss(h):return T-2*b*(1-(g0*h).cos()) if h>=0 else a(0)
 def q(h):
    v=(1-ss(h)/t).sqrt()
    return (1-v)/(1+v)
 hs={h:1 for h,k in angles(i,j)}
 if ij==26:hs.update({19:2,13:2});del hs[3]
 tab=phase(ij,lim)
 qc=[q(h) for h in keys];L=mat(len(keys),len(keys));V=[]
 t0=4*float(T/t)
 y=(cos+1)/2
 W=CubicSpline(v,data[str(ij)])(np.arccos(2*y*float(T/t)-1))+np.log(float(T/t))-.5*np.log(1-y*float(T/t))
 if str(ij)+"_"+str(float(lim)) in data0:W=data0[str(ij)+"_"+str(float(lim))]
 co=[(a(float(cc)),a(float(ww))) for cc,ww in zip(cos,w*W/2)]
 for k,(h,p) in enumerate(zip(keys,qc)):
    # outer sqrt v(1-v) etc
    log=sum((1-p*p)*y/(1+p*p-2*p*x) for x,y in co)
    den=T-ss(h)
    U=(t-ss(h)).sqrt()
    log+=sum(y/(den+x) for x,y,_ in tab)*U
    d=sum(z/(den+x) for x,_,z in tab)*U
    coeff=(1-p*p).sqrt()/2*a("5.32729")/b.sqrt()/(1 if i==j else p)
    for e,h0 in hs.items():
       if h!=e:coeff*=((p-q(e))/(1-p*q(e)))**h0
    if h in hs:coeff*=(-2*b*sin(h)/(4*t*(1-p)/(1+p)**3*(1-p*p)))**hs[h]
    for l,r0 in enumerate(qc[:k+1]):
        c=(1-r0*r0).sqrt()/(1-p*r0)
        for s in qc[:l]:c*=(p-s)/(1-p*s)
        L[k,l]=c
    V.append(((coeff*log.exp()).mid(),d.mid()))
 return L.inv().mid(),V
def cv(X):return np.array(X.tolist(),float)
def mats(la,lim,sign=1):
    la=a(str(la))
    d=getc(la,sign);result=[]
    for (ij,hh),l in zip(d.items(),lim):
        L,V=fast(ij,l,tuple(hh.keys()))
        R=mat(len(hh),13)
        for t,((j,c),(x,y)) in enumerate(zip(hh.values(),V)):
            R[t,j]=c*x*(y*la).exp()
        result.append((L*R).mid())
    return result
def pinv(A):return ((A.transpose()*A).inv()*A.transpose()).mid()
def stack(Y):return mat([row for t in Y for row in t.tolist()])
def proj(M,keep):
    A=stack(M)
    X=mat([[q[i] for i in keep] for q in A.tolist()])
    R=mat([[q[i] for i in range(13) if i not in keep] for q in A.tolist()])
    L=pinv(R);G=A.nrows()
    Y=cv(X-R*(L*X))
    Z=cv(mat([[int(i==j) for j in range(G)] for i in range(G)])-R*L)
    E0,F0=np.linalg.eigh(Z)
    return np.column_stack([Y,F0[:,:R.ncols()]]), L, X
def solve(la,lim=[3]*5,sign=1,pr=False,keep=[0,1,2],goal=[1,.9717,.1936]):
 M=mats(la,lim,sign)
 P,L,Y=proj(M,keep)
 cuts=np.cumsum([A.nrows() for A in M])
 mat0=np.split(P,cuts[:-1])
 def sol(x):
    A=np.vstack([np.sqrt(abs(a))*f for a,f in zip(x,mat0)])
    c=np.array(goal)
    t=np.linalg.lstsq(A[:,len(c):],-A[:,:len(c)]@c,rcond=1e-14)[0]
    return np.r_[goal,t],np.array([np.linalg.norm(z@np.r_[goal,t])**2 for z in mat0])
 def obj(x):
    c,a=sol(x)
    return -x@a,-a
 n=len(M);x=np.ones(n)/n
 sc=-obj(x)[0]
 opt=minimize(lambda x:tuple(t/sc for t in obj(x)),x,jac=True,method='SLSQP',bounds=[(1.e-10,1)]*n,constraints={'type':'eq','fun':lambda y:sum(y)-1},tol=1e-10,options={'maxiter':300})
 c,a0=sol(opt.x)
 val=cv(L*(mat((P@c).reshape(-1,1).tolist())-Y*mat(np.array(goal).reshape(-1,1).tolist()))).ravel()
 u0=np.zeros(13);u0[keep]=goal;u0[[i for i in range(13) if i not in keep]]=val
 sens=sum(t*z[:,:len(goal)].T@(z@c) for t,z in zip(opt.x,mat0))
 print(la,lim[-1],lim[0],round(np.sqrt(-opt.fun*sc),5),np.round(opt.x,3),np.round(u0[1:5],6),np.round(sens,4),opt.success,flush=True)
 if pr:print(u0,np.sqrt(a0))
 return -opt.fun*sc
if __name__=='__main__':
 for ll in [2.6,3.3,3.9,4.6]:
    for la in [0,.004,.01,.02,.03,.04]:
        solve(la,[ll]*4+[2.5])

