from math import *
import cmath as cm
B=2*cos(pi/5); G=B*2*cos(pi/30);d=B+G;D=2*B*cos(7*pi/30);I=1+D
def info(x,h,i=2,g=I):
    w=x+1j*h*pi/30;m=cm.sqrt(G**2+B**2+2*G*B*cm.cosh(w))
    a=((m*m+B*B-G*G)/(2*m)).real; c=m.real-a; k=(B*G*cm.sinh(w)/m).imag
    return a,c,k,(i-a)*(g-c)-k*k
def E(x,h,g=I,j=4.418,b=B,gs=G):
    L=(g+b-j)/2; D0=b-L;H=cosh(x)
    if D0>0 and D0>=L*tanh(x):return g*(j-b)-gs*gs-2*gs*L*cos(h*pi/30)/H+2*j*(D0-sqrt(D0*D0-L*L*tanh(x)**2))
    return 0
if __name__=='__main__':
 for z in range(13):
    print(z,[next((i/100 for i in range(101) if f(i/100,z)),None) for f in [lambda x,h:E(x,h,2*B,4.418,G,B)>0,lambda x,h:E(x,h)>0,lambda x,h:info(x,h)[3]<0,lambda x,h:info(x,h,2.618)[3]<0,lambda x,h:info(x,h,2.989)[3]<0,lambda x,h:info(x,h,3.236)[3]<0,lambda x,h:info(x,h,3.4,3.61)[3]<0]])

