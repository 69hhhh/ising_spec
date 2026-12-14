import numpy as np
D=4*np.cos(6*np.pi/30)*np.cos(7*np.pi/30)
B=2*np.cos(6*np.pi/30)
b,c,d=1.9999,2.618,2.753
def sq(V,Y):
    m=(1+D*D-2*D*(V*Y+1j*np.sqrt((V*V-1)*(1-Y*Y))))**.5
    l=(1-D*D)/(2*m);k=np.sqrt(1-(m/2+l)**2)
    U=l.real;K=k.real;M=m.real
    def margin(i,j,q=(0,0),h=None):
        h=M if h is None else h
        return (i+j-h)/2-np.hypot(U-(i-j)/2+q[0]*(M-h)/2,K+q[1]*(M-h)/2)
    q=(-.65,.964)
    return M,U,K,margin(b,c),margin(c,c),margin(b,d),margin(b,d,q,d),margin(c,c,q,d),margin(b,c,q,4)
if __name__=='__main__':
 V,Y=np.meshgrid(np.linspace(1,2.42,1001),np.linspace(-1,1,1001))
 g1=Y-b+V*(b*b-1)/D
 for A in sq(V,Y):
    h=np.where(g1>0,100,A)
    j=np.unravel_index(h.argmin(),h.shape)
    print(h[j],V[j],Y[j],np.max(A[g1<0]))
 for v in np.arange(1,2.41,.1):
    y=2-3*v/D
    print(round(v,2),round(y,2),*(round(x,3) for x in sq(v,y)))
