from math import *
def conf(q=8):
 a,A,b,B,c=[hypot(z,q) for z in [5.32729,5.33617,8.6197,8.6342,9.11]]
 return a,A,b,B,c
def test(M,root,d,n,h,t=.12,H=.2,q=8,p=4):
 a,A,b,B,c=conf(q)
 W=lambda E:sqrt(E*(.09*p*2+1000*sinh(E/1000)/9))
 k=lambda e:acosh(2*exp(h*(c-e))-1)
 beta=acosh(2*exp(h*c)+1)
 X=lambda e:exp(t*(M-e))*(abs((1-exp(H*(root-e)))/(1-exp(H*(root-M))))**d)*cosh(n*k(e))/cosh(n*k(M))
 tail=exp(t*(M-c))*W(c)/(abs(1-exp(H*(root-M)))**d*cosh(n*k(M)))
 logsize=t*M+d*log((1+exp(H*root))/abs(1-exp(H*(root-M))))+log(cosh(n*beta))-log(cosh(n*k(M)))
 return [round(y,8) for y in (X(a),X(A),X(b),X(B),tail,logsize,t+d*H+n*h)]
def show():
 a,A,b,B,c=conf()
 x=(a+A)/2;y=(b+B)/2
 print(a,A,b,B,c)
 for n in [6,7,8,9]:print('f',n,test(x,y,0,n,.2))
 for n in [16,18,20,22,24]:
  for H in [.12,.2,.4]:print('r',n,H,test(y,x,4,n,.19,H=H))
if __name__=='__main__':show()

