from sev5 import *
import sys
from flint import arb as B,arb_mat as BM,ctx,fmpq
def dataread(nlev):
    raw=json.loads(Path(f'tmp/exploration/gram{nlev}.json').read_text())
    ctx.prec=850
    mm=list(map(tuple,raw['words']))
    W=words+[x for x in mm if x not in words]
    ii=[mm.index(x) for x in W]
    S=BM([[B(1)/B(str(mp.fprod(h[j] for j in w))) if i==k else 0 for i in range(len(W))] for k,w in enumerate(W)])
    g=S*BM([[B(fmpq(raw['g'][i][j])) for j in ii] for i in ii])*S
    return W,g
def calc(W,g):
    ix=[(i,W.index(w[1:])) for i,w in enumerate(W) if w and w[0]==7]
    shift=B('1.0000000325')
    N=len(W)
    T=BM([[int(i==0) for i in range(N)]]+[[int(k==i)-shift*int(k==j) for k in range(N)] for i,j in ix])
    V=g*T.transpose()*(T*g*T.transpose()).inv()
    a0=mp.matrix([mp.mpf(V[i,0].mid().str(95,radius=False)) for i in range(N)])
    def factor(g):
        n0=g.nrows()
        if n0==1:
            v=g[0,0]
            assert v>0,v
            return BM([[(1/v.sqrt()).mid()]])
        ix=n0//2
        G=g.tolist()
        A=BM([row[:ix] for row in G[:ix]])
        K=BM([row[:ix] for row in G[ix:]])
        C=BM([row[ix:] for row in G[ix:]])
        L=factor(A)
        b=K*L.transpose()
        R=factor((C-b*b.transpose()).mid())
        d=-(R*b*L).mid()
        return BM([row+[0]*(n0-ix) for row in L.tolist()]+[k0+r0 for k0,r0 in zip(d.tolist(),R.tolist())])
    L=factor(g)
    print('Cholesky',N,'condition',max(float(L[i,i]) for i in range(N)),flush=True)
    P=mp.matrix([[mp.mpf(a.mid().str(95,radius=False)) for a in rr] for rr in L.tolist()])
    print('norm',mp.nstr(mp.norm(P*a0),15),flush=True)
    return a0,P
def ch3(cc,j,a0,P7,W):
   sa=cc.S
   X0=(1+(1-r[j]**2)/sa +np.outer([1,-1],np.sqrt((1-cc.t/sa)*(1-(1-r[j])**2/sa))))/2
   X0=X0.flatten()
   deg=max(sum(w) for w in W)
   mat=mp.matrix(len(W),deg+1)
   for i,l in enumerate(W):
      for q in range(1<<len(l)):
        k0=sum(s for h,s in enumerate(l) if q>>h&1)
        r0=mp.fprod(single(j,t) for h,t in enumerate(l) if not q>>h&1)
        for h0 in range(deg+1-sum(l)):
            mat[i,k0+h0]+=r0*math.comb(deg-sum(l),h0)/math.comb(deg,k0+h0)
   AtX=np.array([math.comb(deg,q)*X0**q*(1-X0)**(deg-q) for q in range(deg+1)])
   Z7=(cv(P7*mp.diag(a0)*mat)@AtX).reshape(len(W),2,N)
   cc.Z=np.concatenate([cc.Z,Z7/np.sqrt(m*m*sa-28)])
   return cc
def test(nlev):
    import sev5
    W,g=dataread(nlev)
    sev5.W=W
    a0,P7=calc(W,g)
    cc=sub(adg,4,[0,1,5],a0[:n,:])
    cc=ch3(cc,4,a0,P7,W)
    cc.b[-1]=0
    Q=eval5([cc],160)
    cc.b[1]*=.86
    Q=eval5([cc],160)
    cc.b[1]/=.86
    for ids in [[0,1,2,5],[0,1,3,5],[0,1,2,3,5],[0,1,4,5]]:
        c0=sub(adg,4,ids,a0[:n,:]);c0.Z=cc.Z;c0.b[-1]=0
        if 3 in ids:c0.b[ids.index(3)]=-33.94*adg.c[3]
        print('id',ids,c0.b)
        eval5([c0],120)
if __name__=='__main__':test(int(sys.argv[1]))

