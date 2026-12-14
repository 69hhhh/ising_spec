from response_cylinder import *
from pathlib import Path
def save(k,x):np.save('tmp/exploration/c_'+k+'.npy',x)
p=1.55
g=9*p**1.875
H,V=getHV(30,0,30,g)
n=len(H)
e,U=eigh(H,driver='evd',check_finite=True)
U[:,1:3]*=np.sign(U[:,0]@(V@U[:,1:3]))
print(n,e[:5],flush=True)
save('e',e)
save('v',U.T@V@U)
del V,H
for i,c in [(1,13.54),(2,18.68)]:
    S=g**2*block_diag(*[gram(30,0,b,30,c) for b in [0,1]])+.00055*np.eye(n)
    R=U.T@S@U
    save(str(i),R)
    print('S',i,R[:3,:3],flush=True)
    del S,R

