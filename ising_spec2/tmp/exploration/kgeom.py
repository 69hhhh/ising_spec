from vgeo import *
def score(v,ANG,G,den=24):
 x=ANG*np.pi/30;a=np.cos(x);k=np.sin(x);m=B+2*a
 r1,r2,j,o,f=v
 r=np.array([np.sin(r1),np.cos(r1)])*(1-j)
 h=np.array([np.sin(r2),np.cos(r2)])*j
 Y=h*np.array([-1,1])
 q=np.array([-1,2*k])/(3-2*a)*1.0003
 v=max(1-j,r@q) if G[0]<2.1 and G[1]<2.7 else 1-j
 w=max(j,h@q) if G[2]<2.1 and G[3]<2.7 else j
 S=np.array([.5*f*(v+w),o])
 X=np.array([(S+r)/2,(S-r)/2,(-S+Y)/2,(-S-Y)/2])
 obj=m*S[0]-(r[0]+h[0])*B/2+(r[1]+h[1])*k
 return obj/Q(X,G,den)
if __name__=='__main__':
 for ang in [8,8.5,9,10,11,12,13,14,15]:
  for G in [gap(t=2.753,a=2.618),gap(t=2.753,d=2.753),gap(a=2.618,d=2.753),gap(a=2.618,e=2.753),gap(a=2.618,b=2.618),gap(d=2.753,e=2.753)]:
   r=differential_evolution(lambda v:-score(v,ang,G),[(-1.65,.5),(-1.65,.5),(.01,.99),(-.3,.3),(-.2,1 if ang<=9 else 3)],tol=.00025,popsize=4,seed=42)
   print(ang,G[:4],G[6],round(score(r.x,ang,G,200),6),r.x.round(4),flush=True)

