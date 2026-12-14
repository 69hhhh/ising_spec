import numpy as np
D=4*np.cos(6*np.pi/30)*np.cos(7*np.pi/30)
B=2*np.cos(6*np.pi/30)
b,c,d=1.9999,2.618,2.753
a=(b+c-d)/2; b1=b-a; c1=c-a
K,E=np.meshgrid(np.linspace(0,1,1001),np.linspace(-1,1,1001));F=np.sqrt(D*D-K*K)
m=E+F;u=(E-F)/2;dom=E*E+K*K<=1
delta=(b-c)/2
def mg(t,i,j):
 return (i+j-t)/2-np.hypot(u-.325*(m-t)-(i-j)/2,K+.482*(m-t))
def short(U,V,W,t=.582):
    return a-np.hypot(u-(U-V)/2,K-W)-t*(m-U-V)
if __name__=='__main__':
 g=(b+c-m)/2-np.hypot(u-delta,K)
 plane=np.minimum.reduce([mg(4,b,c),mg(d,b,d),mg(d,c,c)])
 def bounds(x,S):
    print(x[S].min(),x[S].max())
 for bad in [dom&(g<.002),dom&(g<.01),dom&(g<.025)]:
    for x in [E,K,m,mg(4,b,c),mg(d,b,d),mg(d,c,c),K+.482*(m-4)]:bounds(x,bad)
    print('plane use worst',np.maximum(g,plane)[dom].min())
    print('short', np.maximum(short(np.minimum(.8,m-1.54),1.53,.68),np.where(m>2.63,short(.99,1.63,.37),-1))[bad].min())
    print()
 for mm in np.arange(1.85,3.26,.05):
    S=dom&(m>mm-.01)&(m<mm+.01)
    use=S&(plane>.001)
    print(round(mm,2), round(g[S].min(),4),round(K[S].max(),4),round(K[use].min(initial=2.),4), round(g[S&~use].min(initial=2),4))
