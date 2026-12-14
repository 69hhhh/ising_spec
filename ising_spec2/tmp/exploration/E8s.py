from m8 import *
from interad import F
F=F/2.45*1.308558
m=5.3354408
def A(i):
 if i==1:return [0]
 u,v,k,l={2:(1,1,6,6),3:(1,1,1,1),4:(2,2,7,7),5:(2,2,4,4),6:(2,2,1,1),7:(4,4,6,6),8:(5,5,6,6)}[i]
 return [x+k for x in A(u)]+[x-l for x in A(v)]
from collections import Counter
def blocks(i,j):
 c=Counter((a+x-y)%60 for a in [2,28,10,20,12,18] for x in A(i) for y in A(j))
 return {a:(c[a]-c[60-a])//(2 if a==15 else 1) for a in range(1,16) if c[a]!=c[60-a]}
def rat(i,j,b,by=0):
 t=np.sin(g*b)
 return np.prod([ ((t+np.sin(g*k))/(t-np.sin(g*k)) if k!=b and k!=30-b else 2*np.tan(g*b))**n for k,n in blocks(i,j).items()])
def show(i,j):
 b0=blocks(i,j)
 print((i,j),'blocks',b0)
 for h in range(29,0,-1):
  k=b0.get(min(h,30-h),0)
  if not k:continue
  a=np.sqrt(r[i]**2+r[j]**2+2*r[i]*r[j]*np.cos(g*h))
  R=rat(i,j,h)
  if R<0 and k==1:continue
  if k==1 and val(a).isnumeric():
    l=int(val(a))
    G=np.sqrt(abs(R));L=np.sqrt(r[i]*r[j])*np.sin(g*h)*G*F[l]/np.pi/m
    print(h,'->',l, 'G',round(G,6),'L',round(L,8))
  else:print(h,'? ',val(a),'order',k,'+' if R>0 else '-')
if __name__=='__main__':
 for i,j in [(1,4),(1,5),(1,6),(2,4),(3,3),(1,7),(2,6),(4,4),(3,5),(2,5)]:show(i,j)


