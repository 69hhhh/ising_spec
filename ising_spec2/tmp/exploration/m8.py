import numpy as np,itertools as it
g=np.pi/30
z=lambda a:np.exp(1j*a*g)
B=2*np.cos(6*g)
r=np.array([0,1,B,2*np.cos(g),B*2*np.cos(7*g),B*2*np.cos(4*g),B*2*np.cos(g),2*B*B*np.cos(7*g),2*B*B*np.cos(4*g)])
def roots(m):
 for i,j in it.combinations_with_replacement(range(1,8),2):
    for k in range(1,30):
     for l in range(1,31-k):
      if abs(r[i]*z(k)+r[j]*z(-l)-r[m])<1e-8:
        yield i,j,k,l
def val(x):
 if np.min(abs(r-x))<1e-6:return str(np.argmin(abs(r-x)))
 return f'({x:.4f})'
def pairs(m,lim=8):
 for (i,j,k,l),(a,b,c,d) in it.combinations_with_replacement(roots(m),2):
    if max(i,j,a,b)>lim:continue
    for e in [1,-1]:
      t=abs(r[i]*z(k)-r[a]*z(c*e));u=abs(r[i]*z(k)-r[b]*z(-d*e))
      if min(abs(r[1:]-t))<1e-7 or min(abs(r[1:]-u))<1e-7:
        print(f'{i}{j} {k} {l}   {a}{b} {e*c} {e*d}   t {val(t)} u {val(u)}')
if __name__=="__main__":
 print(r,list(roots(8)))
 pairs(8,6)

