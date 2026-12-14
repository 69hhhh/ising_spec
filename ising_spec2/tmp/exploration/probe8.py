from net7c import *
data=np.load('tmp/exploration/Os8.npz')
def power(i,j,h):
    l=min(h,30-h)
    p=blocks(i,j).get(l,0)*(2 if h==15 else 1)
    return p//2+int(p%2 and rat(i,j,h)>0)
def probe(ij,range0,lam=0,degree=None):
 i,j=divmod(ij,10)
 t,O=trans(ij,range0,data[str(ij)],lam)
 pp={h:pol(SS(i,j,h)/t) for h,k in angles(i,j)}
 aa={h:power(i,j,h) for h,k in angles(i,j)}
 if degree:aa.update(degree)
 def coef(h,x):
    t0=4*t*(1-x)/(1+x)**3*(1-x*x)
    return O(x)/t0**aa[h]*np.prod([((x-q)/(1-x*q))**aa[g] for g,q in pp.items() if g!=h])/(np.sqrt(1-x*x)*(x if i!=j else 1))
 for h,k in angles(i,j):
    if aa[h]<=0:continue
    a=coef(h,pp[h])
    if k and aa[h]==1:
        R=-np.sqrt(r[i]*r[j])*np.sin(g*h)*gam(i,j,k,lam)*F[k]/(np.pi*m)
        print('%d[%d] %.3g::%.5g=%.5g'%(h,k,a,R,a*R))
    else: print('%d(x%d) %.4g'%(h,aa[h],a))
if __name__=='__main__':
 for ij in [17,26,35,44]:
    for h in [3.2,4.5]:
        print(ij,h)
        probe(ij,h,0,{angle(*divmod(ij,10),8):0})

