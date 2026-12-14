from shape4 import *
r=[0,1,v,2*cos(g),2*v*cos(7*g)]
def ok(i,j,l):return ''.join(map(str,sorted((i,j,l)))) in ['112','122','123','222']
def angles(i,j,h):
 return np.arccos((r[h]**2+r[i]**2-r[j]**2)/(2*r[h]*r[i]))/g
def L(t):
 for i in range(5):
    if abs(t-r[i])<1.e-4:return str(i)
 return str(round(t,5))
def get():
 for i,j in itertools.combinations_with_replacement(range(1,4),2):
    for l,h in itertools.combinations_with_replacement(range(1,4),2):
      if (i,j)>(l,h):continue
      for m in range(1,4):
        if not ok(i,j,m) or not ok(l,h,m):continue
        a,b,c,d=[angles(x,y,m) for x,y in [(i,j),(j,i),(l,h),(h,l)]]
        for f in [1,-1]:
           k=kk(r[i],r[j],a,b,r[l],r[h],f*c,f*d)
           s,t,u=nn(k)
           if min(t,u)<.001:continue
           print(i,j,l,h,':',m,L(t),L(u),'/',' '.join(str(round(q)) for q in [a,b,f*c,f*d]),flush=True)
if __name__=='__main__':get()
