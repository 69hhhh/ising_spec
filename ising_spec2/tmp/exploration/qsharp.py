from tight import *
import adhard as ad
t7=json.loads(Path('data/seventh.json').read_text())
C,D2=[S*mp.matrix([[mp.mpf(x) for x in r0] for r0 in t7[key]])*S/h[7]**k for k,key in enumerate(("shift","square"),1)]
U=mp.cholesky(G)**-1
e,K=mp.eigsy(U*C*U.T)
v0=G*U.T*K[:,n-1];v0/=v0[0]
def mm(A,B):return mp.fdot(A,B)
def norm(x):return float(mm(x,G**-1*x))**.5
def study(i,pole):
 t=e[pole]
 print("t",i,mp.nstr(t,23),"tA",mp.nstr(t/single(i,7),25))
 t0=t
 for _ in range(1):
    H0=D2-2*t*C+t*t*G
    lam,W=mp.eigsy(U*H0*U.T)
    w0=U.T*W[:,0];t=mm(w0,C*w0)
 print('span',mp.nstr(t,22),'tA',mp.nstr(t/single(i,7),22),'gap',mp.nstr(lam[0],8),mp.nstr(lam[1],8),'mass',float(mm(w0,M*w0)**.5),'norm',float(abs(mm(w0,G[:,0]))**2))
 print('ratios',np.round(np.array([float(mm(w0,G[:,i])/mm(w0,G[:,0])) for i in range(9)]),9))
 return t,w0
if __name__=='__main__':
 print("e",np.array(e.tolist(),float).ravel()[[0,1,-2,-1]])
 tA,wA=study(1,n-1)
 tB=0
 print('alt',mp.nstr(tB/tA-single(2,7),10))
 x0=G*wA/mm(wA,G[:,0])
 print("ratios nonlin",norm(x0-v0),norm(x0-v0))
 ad.R4=singlevec(1)
 for i,c0 in enumerate([aa,ab,adg]):
    j=[1,2,4][i]
    ad.R4=singlevec(j)
    sa=c0.S
    X0=(1+(1-r[j]**2)/sa +np.outer([1,-1],np.sqrt((1-c0.t/sa)*(1-(1-r[j])**2/sa))))/2
    c0.Z=ad.Zmake(x0,X0)
    ix=[[3,0,1],[0,1,2],[0,1,2]][i]
    cc=change(c0,ix,[1,1,1])
    o,qq=opt2([cc],0,220)
    print("actual",o,cc.yc,end=" ")
    ell(cc,qq)
    Z=cc.Z;QZ=(qq@Z.reshape(n,-1)).reshape(Z.shape)
    Y=np.maximum((Z*QZ).sum(0).mean(0),1e-20)
    y=cc.b*np.exp(.5*cc.pi@np.log(Y*cc.h))
    H=cc.H*np.outer(y,y)
    print('H',H)
    for t in [0,.001,.005,.01,.02,.03,.05,.1,.2]:
        if i==0:
           rho=np.exp(-np.array([0,np.sin(20*j0),np.sin(12*j0)])*t/2)
        elif i==1:
           rho=np.exp(-np.array([np.sin(12*j0),np.sin(12*j0)+np.sin(6*j0),0])*t/2)
           rho[2]=-(H[2,:2]@rho[:2])/H[2,2]
        else:
           rho=np.exp(-np.array([np.sin(2*j0)+np.sin(14*j0),np.sin(12*j0)+np.sin(6*j0)-np.sin(2*j0)-np.sin(14*j0),0])*t/2)
        print(t,rho,rho@H@rho)

