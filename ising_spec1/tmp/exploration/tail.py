from tcs import *
def chiral(a,q,M):
 # a=0 external NS level q/2, a=1 R q/2
 I=basis(1-a,q)
 d=q*(a+1)
 if not len(I):return np.zeros(M+1)
 F=[]
 for i in range(d+1):
    J=basis(a,i*(2-a))
    A=cmat(J,I).T if a else cmat(I,J)
    F.append(A@A.T)
 F=np.array(F)
 z=np.arange(M+1)
 # f_R=(1+x)^.5(1-x^2)^(-.125)=(1+x)^.375(1-x)^(-.125)
 def base(s):
    f=np.zeros(M+1)
    f[0]=1
    for i in range(1,M+1):
        f[i]=(.5*s*f[i-1]+(i-2-.25*s)*f[i-2])/i if a else (s*.125+i-1)/i*f[i-1]
    return f
 u,v=base(1),base(-1)
 P=np.einsum('ijk,li->ljk',F,np.where(z[None,:d+1]<=z[:d+1,None],v[z[:d+1,None]-z[None,:d+1]],0))
 G=np.einsum('ijk,li->ljk',P,np.where(z[None,:d+1]<=z[:,None],u[z[:,None]-z[None,:d+1]],0))
 return np.linalg.eigvalsh(G)[:,-1]
if __name__=='__main__':
 for a in [0,1]:
    for q in range(0,21,2):
        c=chiral(a,q,256)
        k=2-a
        print(a,q, np.arange(len(c))[c>.12], c[22//k:32//k].round(4), (c[[50,100,200]]*np.array([50,100,200])**.875).round(3))
