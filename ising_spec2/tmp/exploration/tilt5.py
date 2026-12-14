import numpy as np,itertools as it
def norm(x):return np.sqrt((x*x).sum(-1))
x=np.array([[0,0],[-.218,-.511],[-.77,-.444],[.041,-.039],[-.756,-.5]])
ix=np.array(list(it.product(range(5),repeat=4))).T
i,j,k,l=ix
def get(x):
 d=norm(x[:,None]-x[None])
 a=(x[i]-x[j])+(x[k]-x[l])
 A=(norm(a)+np.minimum(d[i,j]+d[k,l],d[i,k]+d[j,l]))/2
 return A
def tilt(x,m,t):
 d=norm(x[:,None]-x[None])
 i,j,k,l=m
 e=x[i]-x[j]+x[k]-x[l];e=e/norm(e)
 h=np.array([-e[1],e[0]])
 a=sorted([d[i,j]-d[i,k],d[l,j]-d[l,k]])
 v=np.minimum(d[:,j],d[:,k]+(a[0]+t*(a[1]-a[0])))
 r=x@e;z=x@h
 U=np.ptp(r+v)/2;V=np.ptp(r-v)/2
 return r,z,v,U,V
def test(x):
 A=get(x)
 o=set()
 for m in ix.T[np.argsort(-A)[:60]]:
    r,z,v,U,V=tilt(x,m,.5)
    if U+V<.994 or (round(U,3),round(V,3)) in o:continue
    o.add((round(U,3),round(V,3)))
    print(m,'UV',U,V,'r,z,v',*[a.round(3) for a in (r,z,v)])
    for t in [-1,-.5,-.25,-.1,.1,.25,.5,1]:
        y=np.column_stack((np.cosh(t)*r+np.sinh(t)*v,z))
        B=get(y)
        print(t,round(B.max()/(U*np.exp(t)+V*np.exp(-t)),5),ix[:,B.argmax()])
if __name__=='__main__':test(x)
