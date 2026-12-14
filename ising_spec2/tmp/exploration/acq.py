import numpy as np
from scipy.optimize import least_squares
g=np.pi/30
C=2*np.cos(g);J=np.array([7,11,13,17,19,23,29]);Cj=2*np.cos(g*J)
def ev(x):
    h,k,m=x
    X=2*np.cos(g*m);q=np.exp(h-1j*g*k)
    p=X-C*q;r=q*(C*q-X)/(C-X*q)
    a,v=np.roots([1,-p,r])
    return (a**J+v**J+Cj*q**J).imag
if __name__=='__main__':
 for v in [(0.,1,2),(0.,2,3),(0.,3,4),(0.,5,4),(0.,4,3),(0.,3,2)]:
    a=np.array(v)
    U=np.array([(ev(a+t)-ev(a-t))/2.e-6 for t in np.eye(3)*1.e-6]).T
    print(v,np.linalg.svd(U,compute_uv=False));print(U.round(4))
