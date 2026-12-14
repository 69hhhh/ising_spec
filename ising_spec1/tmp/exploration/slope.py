from mfit import *
def lmat(w,g,r=1):
 I=mp.eye(len(w))
 C=mp.matrix([list(I[0,:])]+[list(I[i,:]-r*I[w.index(q[1:]),:]) for i,q in enumerate(w) if q and q[0]==7])
 D=mp.matrix([[0]*len(w)]+[list(-I[w.index(q[1:]),:]) for i,q in enumerate(w) if q and q[0]==7])
 A=C*g*C.T
 a=A**-1
 V=g*C.T*a
 R=g-V*C*g
 print('mass0',mp.nstr(a[0,0],8),'cond1',mp.nstr(mp.mnorm(V*D,'inf'),6))
 M=mp.cholesky(A)**-1
 K=M*D*g*D.T*M.T
 print('cond2',mp.nstr(mp.sqrt(mp.mnorm(K,'inf')),7))
 B=M*C*g*D.T*M.T
 print('cond3',mp.nstr(mp.mnorm(B+B.T,'inf'),7))
 return C,D,A,a,V,R
def go(n):
 w,s,g,h=read(n)
 C,D,A,a,V,R=lmat(w,g)
 for k in range(1,5):
  m=V[:,0]
  mm=(-V*D)**k
  S=mm*R*mm.T
  print('k',k,'pot',mp.nstr(mp.norm(mm*m)*mp.mpf('2.1e-6')**k,4),'err',mp.nstr(mp.sqrt(abs(mp.mnorm(S,'inf')))*mp.mpf('2.1e-6')**k,5))
 for i in s:
  j=w.index((i,))
  print(i,mp.nstr(V[j,0],17),mp.nstr(mp.sqrt(abs(R[j,j])),5),mp.nstr((-V*D*V)[j,0]/V[j,0]-mp.mpf(i)/7,6),mp.nstr(sum(abs(V[j,i]) for i in range(V.cols)),5))
if __name__=='__main__':go(int(sys.argv[1]))

