from m8 import *
F=np.array([0,-.64090211,.33867436,-.18662854,.14277176,.06032607,-.04338937,.01642569,-.00303607])*2.45
st=[[],[2,10,12],[6,8,12,14],[1,3,9,11,11,13],[5,7,9,11,13,15]]
a=5.33
def T(i,s):
 return np.prod([(np.sin(g*s)+np.sin(g*k))/(np.sin(g*s)-np.sin(g*k)) for k in st[i]])
def res(i,s):
 t=np.sin(g*s)
 return 2*np.tan(g*s)*np.prod([(t+np.sin(g*k))/(t-np.sin(g*k)) for k in st[i] if k!=s and k!=30-s])
def calc(i=4):
 D=r[i]
 for j in [1,2,3,4,5,6,7]:
    h=np.arccos((r[j]**2-1-D**2)/2/D)/g
    if np.isnan(h) or abs(round(h)-h)>1e-5:continue
    h=round(h)
    gg=np.sqrt(abs(res(i,h)))
    L=gg*np.sin(g*h)*F[j]*np.sqrt(D)/(np.pi*a)
    print(i,j,h,gg,L)
if __name__=='__main__':
 for i in [1,2,3,4]:calc(i)

