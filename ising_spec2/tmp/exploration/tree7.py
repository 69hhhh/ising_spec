from best7 import *
s=lambda x:np.sin(x*j0)
Xj=[None,[(20,1),(12,2),(2,3)],[(24,1),(18,2),(14,3),(8,4)],[(29,1),(21,2),(19,0),(13,4),(11,0),(3,5)],[(25,2),(21,3),(17,4),(15,0),(11,5),(7,6)],[(28,3),(22,4),(20,0),(18,0),(14,6),(12,0),(10,0),(4,7)],[(25,4),(23,0),(19,5),(17,0),(15,0),(13,0),(9,7),(7,0)],[(27,5),(23,6),(21,0),(19,0),(17,0),(15,0),(13,0),(11,0),(9,0),(5,8)]]
def angles(i,j):
 if i==1:return Xj[j]
 if i==j==2:return [(24,1),(20,2),(18,0),(14,4),(12,0),(8,5),(2,6)]
 if i==2 and j==3:return [(25,1),(23,0),(19,3),(17,0),(15,0),(13,0),(9,6),(7,0)]
 if i==2 and j==4:return [(27,1),(23,2),(21,0),(19,0),(17,0),(15,0),(13,0),(11,0),(9,0),(5,7)]
 raise ValueError((i,j))
def angle(i,j,k):return round(np.arccos((r[k]**2-r[i]**2-r[j]**2)/2/r[i]/r[j])/j0)
def Gamma(i,j,k):
 i,j,k=sorted([i,j,k]); h=angle(i,j,k);return np.sqrt(abs(E8s.rat(i,j,h)))
def SS(i,j,t):
 return r[i]**2+r[j]**2+2*r[i]*r[j]*np.cos(j0*t)
def fastO(cc,p0,times=55):
 w1=(1-p0**2)/(1+p0**2-2*p0*np.cos(v))*w/k
 Z=cc.Z.reshape(len(cc.Z),-1)
 y=np.sum(Z**2,axis=0).reshape(2,-1).mean(axis=0)/len(Z)
 block=0.
 for it in range(times):
    M=(Z*np.tile(w1/y/2,2))@Z.T
    e,U=np.linalg.eigh(M[:n,:n]);f0,K=np.linalg.eigh(M[n:,n:])
    if e[-1]>f0[-1]:z0=U[:,-1]@Z[:n]
    else:z0=K[:,-1]@Z[n:]
    y=((it+3)*y+2*(z0**2).reshape(2,-1).mean(axis=0))/(it+5)
 return np.log(y*cc.h)
chan=[11,12,13,14,15,16,17,22,23,24]
def go(nlev):
 d=prep(nlev)
 out={}
 for ij in chan:
   i,j=divmod(ij,10)
   cc=ca(i,j,*d)
   out[str(ij)]=fastO(cc,.25)
   np.savez(f'tmp/exploration/Os{nlev}.npz',**out)
   print('saved',ij,flush=True)
if __name__=='__main__':go(int(sys.argv[1]))

