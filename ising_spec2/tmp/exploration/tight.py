from chcost import *
def change(c,ix,rr):
 import copy
 h=copy.copy(c)
 h.p=c.p[ix];h.pi=c.pi[ix];h.b=c.b[ix]*rr
 h.H=np.linalg.inv(1/(1-np.outer(h.p,h.p)))
 return h
def opt2(channels,atom=0,N=300,pr=False):
 Q=np.eye(n)/n
 best=None
 for i in range(N):
    out=[c.test(Q) for c in channels]
    A=sum(x for v,x in out)+atom*B0
    e,U=np.linalg.eigh(A)
    o=sum(v for v,x in out)+np.sum(atom*Q*B0)
    if best is None or o>best[0]:best=(o,Q)
    if pr and i in [1,10,50,100,N-1]:
       print(i,'bound',o,'max',e[-1],'parts',[v for v,x in out],flush=True)
    Q=((i+3)*Q+2*np.outer(U[:,-1],U[:,-1]))/(i+5)
 return best
def ell(cc,Q):
 Z=cc.Z;QZ=(Q@Z.reshape(n,-1)).reshape(Z.shape)
 Y=np.maximum((Z*QZ).sum(0).mean(0),1e-20)
 y=cc.b*np.exp(.5*cc.pi@np.log(Y*cc.h))
 H=cc.H*np.outer(y,y)
 print('poly',np.round(H@np.ones(len(y)),4),np.round(np.diag(H)**.5,3))
if __name__=='__main__':
 for c0 in [aa,ab]:
    ix=[3,0,1] if c0==aa else [0,1,2]
    for tt in [1,.98,.96,.93,.9]:
       for yy in ([1,.97] if tt!=1 else [1]):
        cc=change(c0,ix,[1,yy,tt])
        o,Q=opt2([cc],0,220)
        print('bound',tt,yy,round(float(o),5),end=' ');ell(cc,Q)
 for i in [1,.98,.96,.94,.92]:
    cc=change(ab,[0,1,2,3],[1,1,1,i])
    o,Q=opt2([cc],0,220)
    print('ab',i,o,end=' ');ell(cc,Q)

