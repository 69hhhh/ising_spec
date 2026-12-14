from revplot import *
def calc(x,y,alpha=7,beta=0,gg=I,j=4.418):
 u=y+1j*alpha*pi/30;v=x+1j*beta*pi/30
 a=D*cm.cosh(v)+cm.cosh(u); k=D*cm.sinh(v)+cm.sinh(u)
 t=a*a-k*k
 m=cm.sqrt(B*B+t+2*B*a)
 e=((B*B+B*a)/m).real;c=m.real-e;l=(B*k/m).imag
 cr=(2-e)*(gg-c)-l*l
 # k^-=a+k, k^+=a-k ; lambda=-a,p=k
 L=(gg+B-j)/2; d0=B-L
 r=k.real-(a.real+L)*(a.imag/k.imag)
 s2=(a+B)**2-k*k
 K=gg*(j-B)-t.real-2*L*a.real-2*r*k.real+2*j*(d0-sqrt(max(0,d0*d0-r*r)))
 if abs(r)>d0:K=100
 return [cr,K,s2.imag,t.real,t.imag,e,c,l,r]
if __name__=="__main__":
 for x in [.42,.6,.74]:
  for n in range(13):
    y=x-.05*n
    print('%.2f %.2f'%(x,y),*[round(v,4) for v in calc(x,y,gg=B+2*cos(pi/30))[:3]],*[round(v,4) for v in calc(x,y)[:2]], round(calc(x,y,gg=I,j=d)[1],3))
