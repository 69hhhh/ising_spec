from cxplane import *
def view(V,Y,p):
    m=np.sqrt(1+D*D-2*D*(V*Y+1j*np.sqrt((V*V-1)*(1-Y*Y))))
    z=np.sqrt(m*m+p*p)
    l=(1-D*D)/(2*m);k=np.sqrt(1-(m/2+l)**2)
    U=((z*l+1j*p*k)/m).real;K=((z*k-1j*p*l)/m).real;M=z.real
    def margin(i,j,q=(0,0),h=None):
        h=M if h is None else h
        return (i+j-h)/2-np.hypot(U-(i-j)/2+q[0]*(M-h)/2,K+q[1]*(M-h)/2)
    q=(-.65,.964)
    g=lambda i,j:margin(i,j,q,h=np.sqrt(d*d+p*p))
    return M,U,K,margin(b,c),margin(c,c),margin(b,d),g(b,d),g(c,c),margin(b,c,q,4)
p=np.linspace(-3.5,3.5,701)
for a1,a2 in ((2,2),(2,d),(d,d)):
 for v in np.arange(1,2.45,.1):
    y=a1-(a1*a1-1)/(D/v+(a1-a2))
    if y< -1:break
    x=view(v,y,p);k=np.minimum.reduce(x[6:]);j=k.argmax();t=x[3].argmax()
    print(round(v,2),round(y,2),*(round(w,3) for w in [p[j],k[j],x[0][j],x[1][j],x[2][j],x[3][t],p[t]]))
