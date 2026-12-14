import numpy as np
g=np.pi/30
B=2*np.cos(6*g);D=2*B*np.cos(7*g);m=2*B*np.cos(4*g);e=np.cos(8*g);k=np.sin(8*g)
def row(s,x,y,sign):
    z=m-x;w=m-y
    t=x*y;v=z*w
    R=np.sqrt(1-4/t+0j);h=.5*(1+R)
    l=(v+1-B*B+sign*np.sqrt((v-(1+B)**2)*(v-(1-B)**2)+0j))/(2*v)
    d=2*np.cos(6*s*g)/B**s
    P=h**s+(1-h)**s;Q=l**s+d*(1-l)**s
    Pp=s*(h**(s-1)-(1-h)**(s-1))/(t*t*R)
    Qp=s*(l**(s-1)-d*(1-l)**(s-1))*l*(1-l)/(2*v*l-v-1+B*B)
    return np.array([x**s*P+z**s*Q,s*(x**(s-1)*P-z**(s-1)*Q)+t*x**(s-1)*Pp-v*z**(s-1)*Qp,x**(s+1)*Pp-z**(s+1)*Qp])
for j in [-1,1]:
    for a in np.linspace(.65,k,10):
        x=e-1j*a
        M=np.array([row(s,x,x.conjugate(),j) for s in (7,11,13,17)])
        print(j,round(a,5),np.round(M[:,0].imag,4),np.round(M[:,0].real,4),np.linalg.det(M[:2,1:]))
    print(M)
print(m,D,e,k)
for b,c in [(2,2.618),(2.618,2.618),(2,2.706)]:
    print(b,c,((b-e)*(c-m+e))**.5)

