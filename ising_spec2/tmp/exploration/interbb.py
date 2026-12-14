from bbhard import *
def interpbb():
 Y=optimize(poles[1],2)[1];print('poles',poles)
 c=np.array([rescale(i,poles,Y) for i in range(7)]+[O(0,Y)*np.prod(-poles)])
 pp=np.r_[poles,0];g0=-m*B/(9*15/8)
 goal=np.array([4.64691490590,-59.329704042,0,-85.556234986,0,-2.55641376837,.00353539929084,g0])
 print('target',goal,'scaled',c,c*goal)
 def interp(ix,gg=goal):
    G=np.sqrt((1-pp**2)[:,None]*(1-pp**2)[None,:])/(1-np.outer(pp,pp))
    H=np.linalg.inv(G[np.ix_(ix,ix)])
    X=G[:,ix]@H
    mean=X@(c*gg)[ix];var=1-(X*G[:,ix]).sum(1)
    return mean/c,np.sqrt(np.maximum(var,0))/np.abs(c),np.sqrt((c*gg)[ix]@H@(c*gg)[ix]),X*c[ix]/c[:,None]
 for ix in [[7,0],[7,0,1],[7,0,1,3],[7,0,1,3,5],[7,0,1,3,5,6]]:
    v,e,n,W=interp(ix)
    print(ix,n,'mean',v,'std',np.round(e,6))
    print('D,F,G coefficients',W[[3,5,6],:])
interpbb()
