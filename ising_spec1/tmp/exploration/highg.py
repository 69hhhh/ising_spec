from verify_plane import *
def show(g):
 H,V=getHV(24,0,24,g)
 e,U=diag(H)
 a=g/9; P=a**(8/15);C=11.045*P**2*(.07**(-1/15))
 print('g, P, C',g,P,C)
 v=U.T@V@U-P**.125*1.30*np.eye(len(H))
 print('Eigen',e[:6],(e[:6]-e[0])/P)
 print('V',v[:3,:3]*P**(-.125))
 print('other',np.linalg.norm(v[3:,:3],axis=0))
 print('oriented term',np.prod(v[[0,0,1],[1,2,2]])*P**1.625)
 for i in range(4):
  c0=np.ceil(100*(C+e[i]))/100
  S=schur(24,0,24,c0,g)
  D=.0005*(g/9)**2+.000002
  ev,_=diag(H-S)
  w=ev[i]-D;R=U.T@S@U+np.eye(len(H))*D
  X=e-e[i];X[i]=1;X=1/X;X[i]=0
  t=np.sqrt(abs(X));k=maxeig((R*t).T*t);m=sqrt(maxeig((R*X).T*X))
  u=R[i,i]**.5/(1-k*1.05);de=m*u*1.05
  print('i',i,'c',c0,'lo',w,'d',e[i]-w,'s',R[i,i],'maxS',maxeig(R),'k,m,u,del',k,m,u,de)
  if i<3:
   for j in range(3):
    if i==j:continue
    z=v[:,j]*X; zn=np.linalg.norm(z);z[j]+=1/g
    print(i,j,'Gv',zn,'lin',sqrt(z@R@z), 'est',u*sqrt(z@R@z)+zn*de*(e[i]-w))
if __name__=='__main__':
 for g in [13.5,15]:show(g)
