from probe8 import *
def costs(ij,lim,lam):
 i,j=divmod(ij,10)
 t,O=trans(ij,lim,data[str(ij)],lam)
 hs={h:power(i,j,h) for h,k in angles(i,j)}
 if ij==35:hs.update({21:2,17:1,13:2,9:1})
 if ij==26:hs.update({19:2,17:1,13:2,11:1})
 if ij==44:hs.update({20:2,18:1,16:2,14:1,12:2,10:1})
 h=angle(i,j,8)
 R=-np.sqrt(r[i]*r[j])*np.sin(g*h)*gam(i,j,8,lam)*F[8]/(np.pi*m)
 pp={d:pol(SS(i,j,d)/t) for d in hs}
 p=pp[h]
 a=abs(R*O(p)/((4*t*(1-p)/(1+p)**3)*(1 if i==j else p)*np.sqrt(1-p*p)))
 ls=[(d,abs((p-v)/(1-v*p))) for d,v in pp.items() if d!=h for _ in range(hs[d])]
 print(ij,lim,lam,'n',len(ls),'mp',round(p,3),'cost',round(a,3))
 for order in [ls,ls[::-1],sorted(ls,key=lambda a:hs[a[0]]==1)]:
    b=a;st=[]
    for d,x in order:
       b*=x;st.append('%d:%.3g'%(d,b))
       if b<1:break
    print(' '.join(st))
if __name__=='__main__':
 for ij in [17,26,35,44]:
    for lim in [2.6,3.8,4.8]:
        costs(ij,lim,.04)

