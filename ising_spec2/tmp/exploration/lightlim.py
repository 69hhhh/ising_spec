from test_res import *
from scipy.special import beta
def calc(x,l=.144):
 t=-(1-x)*(1-u**2*x)/x
 z=(1-np.sqrt(1-t/den))/(1+np.sqrt(1-t/den))
 c=15/8*9*u**.5/5.337*(1-x)**2/x
 A=coef(z0,3)*l
 d=(z-z0)/(1-z*z0)
 M=1/coef(z,3)*c/t
 return M*(A*np.sqrt(1-d*d)-abs(d)*np.sqrt(1-A*A)),M,d
def integrated(a,b,l=.144):
 x=(1-np.cos(tt))/2
 W=w*x**a*(1-x)**b/beta(a+1,b+1)*np.pi/2*np.sin(tt)
 f,c,d=np.array([calc(t,l) for t in x]).T
 Y=W*c*np.sqrt(1-d*d)
 m=Y.sum()
 s=np.sqrt(max(0,Y@(np.outer(d,d)/(1-np.outer(d,d)))@Y))
 A=coef(z0,3)*l
 return np.round([f@W,m*A-s*np.sqrt(1-A*A)],7)
if __name__=='__main__':
 from nulltest import *
 n=24
 v,t=goals(n)
 X=(1-np.cos(tt))/2
 # roots use independent quadrature
 xx,ww=roots_legendre(150)
 xx=(xx+1)/2;ww/=2
 F=v@get(n,t,xx)
 for a0 in [2,3,4,5,6,7,8,10]:
    for b0 in [10,12,14,16,18,21]:
       aa=a0
       bb=b0*(aa+1)-aa-2
       g=F@(ww*xx**aa*(1-xx)**bb/beta(aa+1,bb+1))
       m,y=integrated(aa,bb)
       c=aa+bb+1
       s=math.exp(math.lgamma(c+1)-math.lgamma(aa+1)+.5*(math.lgamma(2*aa+1)-math.lgamma(2*c+1))+(1+bb)*math.log(2))
       cost=math.sqrt(math.pi)*(bb+1)**1.5/(2*48*math.pi)*1.5
       print(aa,bb,'gap',round(m-g,5),round(y-g,5),'base',round(g,5),'allowed eps',round((y-g)/2/s/np.sqrt((1+cost/aa)*(1+cost/c)),6))

