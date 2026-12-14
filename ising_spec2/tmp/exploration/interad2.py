from adhard import *
from interad import F,res,g
A=1.309/2.45
def R(j,h):return np.sqrt(abs(res(4,h)))*np.sin(g*h)*F[j]*np.sqrt(D4)/(np.pi*m)*A
goal=np.array([R(j,h) for j,h in [(2,25),(3,21),(4,17),(0,15),(5,11),(6,7)]])
for how in [1,2]:
 Y=optimize(poles[2],how)[1];print(how,'poles',poles,'target',goal)
 c=np.array([rescale(i,poles,Y) for i in range(6)])
 print('scaled',c,c*goal)
 def interp(ix,gg=goal):
    G=np.sqrt((1-poles**2)[:,None]*(1-poles**2)[None,:])/(1-np.outer(poles,poles))
    H=np.linalg.inv(G[np.ix_(ix,ix)])
    X=G[:,ix]@H
    mean=X@(c*gg)[ix];var=1-(X*G[:,ix]).sum(1)
    return mean/c,np.sqrt(np.maximum(var,0))/np.abs(c),np.sqrt((c*gg)[ix]@H@(c*gg)[ix]),X*c[ix]/c[:,None]
 for ix in [[0,1],[0,1,2],[0,1,2,4],[0,1,2,5],[0,1,2,4,5]]:
    v,e,n,W=interp(ix)
    print(ix,n,'mean',v,'std',np.round(e,6))
    print('F,G coefficients',W[4:,:])

