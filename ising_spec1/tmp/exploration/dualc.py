from mfit import *
phi=(1+mp.sqrt(5))/2
def curves(u,case,y=None):
 if case==0:return {s:2*mp.cos(s*mp.acos(u/2))/u**s for s in scal}
 if case==1:return {s:1/(2*mp.cos(s*mp.acos(1/(2*u)))*u**s) for s in scal}
 a=mp.acos((1+y**2-u**2)/(2*y))
 b=mp.acos((u**2+y**2-1)/(2*u*y))
 return {s:mp.sin(s*a)/mp.sin(s*b)/u**s for s in scal}
def test(u,case,eps,y=None,p=False):
 cs=curves(u,case,y)
 D=mp.diag([mp.fprod(cs[i] for i in w) for w in words])
 X=invG+eps*D*invG*D
 V=mp.inverse(X)
 delta=1/mp.mpf('.929895')+eps/mp.mpf('.0207')-1/V[0,0]
 if p:
  print('margin',mp.nstr(delta,6),'z0',mp.nstr(V[1,0]/V[0,0],12))
 return delta
def run(n):
 global invG,words,scal,g
 words,scal,g,_=read(n)
 invG=mp.inverse(g)
 print('degree',n)
 for case in range(3):
  for e in [.0001,.003,.02,1]:
   print('case',case,e)
   def fun(u,d=0):
    if case==2:
     a=mp.acos(u/2)
     cc=2*mp.cos(a-mp.pi/6)
     return test(u,case,e,cc+d)
    return test(u,case,e)
   z=fun(phi);dx=mp.mpf('1.e-10')
   h=fun(phi+dx);m=fun(phi-dx);k=h+m-2*z;l=h-m
   r=-dx*l/(2*k);dev=mp.sqrt(r**2-2*dx**2*z/k)
   if case==2:
    p=fun(phi,dx);q=fun(phi,-dx)
    k2=p+q-2*z
    k3=fun(phi+dx,dx)-h-p+z
    print('angles',float(k/dx**2),float(k2/dx**2),float(k3/dx**2),mp.nstr(1-k3*k3/(k*k2),5))
    print('when free',mp.nstr(dev/mp.sqrt(1-k3*k3/(k*k2)),5))
   print('marg',float(z),'shift',mp.nstr(r,6),'dev',mp.nstr(dev,6),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))

