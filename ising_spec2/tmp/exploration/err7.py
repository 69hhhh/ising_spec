from sev5 import *
import json
def makeCov(W,G7):
    N=len(W)
    shift=mp.mpf('1.0000000325')
    mt=mp.mpf('.00000105')
    T=mp.matrix([([int(i==0) for i in range(N)])]+[[int(i==j)-shift*int(W[i]==w[1:]) for i in range(N)] for j,w in enumerate(W) if w and w[0]==7])
    E=mp.matrix([[0]*N]+[[int(W[i]==w[1:]) for i in range(N)] for j,w in enumerate(W) if w and w[0]==7])
    V=G7*T.T*(T*G7*T.T)**-1
    c=V[:,0];R=G7-V*T*G7
    U=V*E*mt
    print("cnorm",mp.nstr((c.T*(G7**-1)*c)[0],13),"maxU",mp.nstr(mp.norm(U,'inf'),8))
    m0=mp.eye(N)
    R0=mp.matrix(N)
    parts=[]
    for j in range(5):
        v=m0*c
        parts.append(m0*R*m0.T*mp.mpf('.00245'))
        m0=m0*U
        u=m0*c
        parts.append(u*u.T if j!=4 else m0*G7*m0.T/mp.mpf('.942'))
    return c,parts
def bernMat(j,mw):
   deg=45
   mat=mp.matrix(len(mw),deg+1)
   for i,l in enumerate(mw):
      for q in range(1<<len(l)):
        k0=sum(s for h,s in enumerate(l) if q>>h&1)
        r0=mp.fprod(single(j,t) for h,t in enumerate(l) if not q>>h&1)
        for h0 in range(deg+1-sum(l)):
            mat[i,k0+h0]+=r0*math.comb(deg-sum(l),h0)/math.comb(deg,k0+h0)
   return mat
def geterr(c0,j,Q,parts,L,P7):
   sa=c0.S
   xi=(1+(1-r[j]**2)/sa +np.outer([1,-1],np.sqrt((1-c0.t/sa)*(1-(1-r[j])**2/sa))))/2
   X0=xi.flatten()
   B=np.array([math.comb(45,q)*X0**q*(1-X0)**(45-q) for q in range(46)])
   m0=bernMat(j,W)
   def matfix(U,Q0):
       d,U0=np.linalg.eigh(Q0)
       print('Tr',d.sum(),d[-6:])
       J=mp.matrix(np.array(U0[:,d>1e-6]*np.sqrt(d[d>1e-6])).T.tolist())*U
       return J.T*J
   X=matfix(L,Q[:n,:n]);Y=matfix(P7,Q[n:,n:])
   def inner(e0):
       Z=m0.T*mp.matrix([[e0[i,l]*Y[i,l] for i in range(len(W))] for l in range(len(W))])*m0
       Z1=m0[:n,:].T*mp.matrix([[e0[i,l]*X[i,l] for i in range(n)] for l in range(n)])*m0[:n,:]
       def ev(aa):return ((cv(aa)@B)*B).sum(0).reshape(2,-1).mean(0)
       return ev(Z)/(m*m*sa-28)+ev(Z1)
   nom=inner(parts[0])
   for i,v0 in enumerate(parts[1:]):
     e0=inner(v0)
     print('err',i,np.min(e0),np.max(np.sqrt(abs(e0/nom))),np.mean(np.sqrt(abs(e0/nom))),flush=True)
def extract(cc,Q):
   def out(P0,Q0):
       d,U0=np.linalg.eigh(Q0)
       J=mp.matrix(np.array(U0[:,d>1e-7]*np.sqrt(d[d>1e-7])).T.tolist())*P0
       return [[int(v*mp.mpf('1e82')*mp.fprod(1/h[x] for x in w)) for w,v in zip(W,row)] for row in J.tolist()]
   return [out(L,Q[:n,:n]),out(P7,Q[n:,n:])]
if __name__=='__main__':
 c7,parts=makeCov(W,G7)
 P7=mp.cholesky(G7)**-1
 cc=sub(adg,4,[0,1,4],c7[:n,:]);cc=ch2(cc,4,c7,P7)
 cc.b[-1]=0;cc.b[1]*=.87
 Q0=eval5([cc],450)
 Path("tmp/exploration/adc_w.json").write_text(json.dumps(extract(cc,Q0)))
 geterr(cc,4,Q0,[c7*c7.T]+parts,L,P7)

