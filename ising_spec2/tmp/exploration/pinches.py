from E8s import *
def id(x):
 i=int(np.argmin(abs(abs(x)-r)))
 if abs(abs(x)-r[i])>1.e-8 or i==0:return 0,0
 k=np.angle(x)/g
 if abs(round(k)-k)>1.e-7:return 0,0
 return i,round(k)%60
def alt(i,j,h):
 for d in range(1,7):
  for k in range(-30,30):
   c,u=id(r[i]*z(h)-r[d]*z(k))
   e,v=id(r[j]+r[d]*z(k))
   if not c or not e:continue
   # d between? dual diagram projection q_d in i,-j, q_c=q_i-q_d, q_e=q_j+q_d
   # internal c,e output has reversed spatial sign, need c,e with smaller magnitudes
   if not (h<k<30 and np.sin((v-u)*g)>1.e-6):continue
   yield (c,u,d,k,e,v,((v-u)%60))
def showX(i,j):
 print("Channel",i,j)
 for b,k in blocks(i,j).items():
    if k==1 and b!=15:continue
    for h in set([30-b,b]):
      print(h,list(alt(i,j,h)))
if __name__=='__main__':
 for i,j in [(1,3),(1,4),(2,2),(1,5),(1,6),(2,4),(1,7)]:showX(i,j)
