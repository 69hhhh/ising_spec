from verify_plane import *
import inspect
s=inspect.getsource(gram).replace('tail.sum(0).max()<200','tail.sum(0).max()<900').replace("def gram","def gram2")
exec(s)
def bands(P,N):
 g=9*P**1.875
 C=11.045*P**2*.07**(-1/15)
 H,V=getHV(N,0,N,g)
 vals=eigh(H,subset_by_index=(0,5))[0]
 print('P,N,g,C',P,N,g,C,'H',vals,flush=True)
 for i,r in [(1,5.5),(2,8.7),(3,10.42)]:
  c=np.ceil(100*(C+r*P-11.033*P*P+1/24))/100
  S=g*g*block_diag(*[gram2(N,0,a,N,c) for a in [0,1]])
  e=eigh(H-S,subset_by_index=(0,5))[0]
  print('i',i,'c',c,'Ev',e,'lower',(e[i]+11.033*P**2-1/24)/P,'upper',(vals[i]+11.045*P**2-1/24)/P,flush=True)
if __name__=='__main__':
 for P in [1.50,1.55,1.60]:
  bands(P,28)
