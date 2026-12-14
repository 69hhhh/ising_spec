from chcost import *
def test(cc,i):
 t=cc.S;X=(1+(1-r[i]**2)/t+np.outer([1,-1],np.sqrt((1-cc.t/t)*(1-(1-r[i])**2/t))))/2
 for m0 in [0,115,290,349]:
    x=mp.mpf(X[0,m0])
    y=P*mp.matrix([a[j]*mp.fprod(x**s+single(i,s)*(1-x)**s for s in w) for j,w in enumerate(words)])
    b=np.array(y.tolist(),float).ravel()
    print('zcheck',i,m0,float(x),np.linalg.norm(b),np.linalg.norm(b-cc.Z[:,0,m0]))
for cc,i in [(aa,1),(ab,2),(adg,4)]:test(cc,i)
def interp(cc,ix):
 Q=opt([cc],0,200)
 h=len(Q);Z=cc.Z;QZ=(Q@Z.reshape(h,-1)).reshape(Z.shape)
 Y=np.maximum((Z*QZ).sum(0).mean(0),1e-20)
 y=cc.b*np.exp(.5*cc.pi@np.log(Y*cc.h))
 G=1/(1-np.outer(cc.p,cc.p))
 H=np.linalg.inv(G[np.ix_(ix,ix)])
 print(cc.yc,cc.p,y,'prediction',G[:,ix]@H@y[ix], 'cost',y[ix]@H@y[ix])
interp(ab,[0,1,2]);interp(aa,[0,1,3])
