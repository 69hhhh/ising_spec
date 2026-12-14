from plane import *
H,V=getHV(24,0,24,9)
e,U=eigh(H)
v=U.T@V@U-1.30*np.eye(len(H))
for i,c in enumerate([2.6,7.9,11.2]):
    S=schur(24,0,24,c)+.00025*np.eye(len(H))
    R=U.T@S@U
    T=e-e[i];T[i]=1
    X=1/T;X[i]=0
    P=np.sqrt(np.maximum(X,0))
    print('metrics',i)
    a=1/abs(T);a[i]=0
    print('sii',R[i,i],'k',np.linalg.eigvalsh((R*P).T*P)[-1],'bound G',sqrt(np.linalg.eigvalsh((R*X).T*X)[-1]),'kabs',np.linalg.eigvalsh((R*np.sqrt(a)).T*np.sqrt(a))[-1])
    q=v[:,:3]*X[:,None]
    q[:3]+=np.eye(3)/9
    print('lin', np.sqrt(np.diag(q.T@R@q)), 'Vnorm',np.linalg.norm(v,2),'S',np.linalg.eigvalsh(R)[-1])
