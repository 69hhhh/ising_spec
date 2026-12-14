from schur import *
def est(N=22,g=9,c=1.8):
 V0=1.30
 C=g*c
 H,V,S=data(N,0,g,.93,C,-2.3)
 e,U=eigh(H)
 v=U.T@V@U-V0*np.eye(len(H))
 R=U.T@S@U
 print('range',N,'est',np.linalg.eigvalsh(H-S)[:4]-e[:4], 'v', v[0,:4])
 for i in range(3):
    S= (g*g)*__import__('scipy').linalg.block_diag(*[big(N,0,a,.93,C,e[i]) for a in [0,1]])
    R=U.T@S@U
    y=e-e[i];y[i]=1
    T=1/y;T[i]=0;P=np.sqrt(np.maximum(T,0))
    k=np.linalg.eigvalsh((R*P).T*P)[-1]
    z=sqrt(R[i,i])/(1-k)
    w=z/sqrt(.93*(N+1)-C-e[i])
    m=z*sqrt(np.linalg.eigvalsh((R*T).T*T)[-1])
    J=v[:,:3]*T[:,None]
    J[:3]+=np.eye(3)/g
    lin=z*np.sqrt(np.diag(J.T@R@J))
    print(i, 'kzwm',np.round([k,z,w,m],6),'lin',lin.round(6))
if __name__=='__main__':
 for n in [20,22,24]:
    est(n)
