from verify_plane import *
B=np.loadtxt('../ising_spec1/tmp/gap_bands.txt')
for p in range(16):
    N=24 if p==0 else 20 if p<=12 else 18
    Q=24 if p<=4 else 32 if p<=14 else 34
    H,V=getHV(N,p,Q,9)
    for e in diag(H)[0][int(p==0):]+11.003002:
        if e>14.25:break
        i=int(np.argmin(abs(B[:,1]-np.ceil(e*10000)-1)))
        print(p,round(e,5),i,int(B[i,1]-np.ceil(e*10000)-1),flush=True)

