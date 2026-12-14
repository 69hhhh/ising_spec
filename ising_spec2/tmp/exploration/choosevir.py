from bucheck import *
from stepgate2 import eval_jacobi,cumulative_trapezoid
def actual(v):
    j=np.linspace(0,1,28001)
    f=v@eval_jacobi(np.arange(len(v))[:,None],8,14,2*j-1)
    Y=cumulative_trapezoid(j**14*(1-j)**8*f*f,j,initial=0)
    return lambda E:np.interp(np.exp(-.12*(np.array(E)-5.229)),j,Y/Y[-1])
def fix(file,d=.00012,e=.0006,j=9,save=False):
    k=np.load(file)
    w=k['w'];w[0]+=d;w[j]+=e
    L=np.r_[np.arange(5.22,20,.0003),np.arange(20,30,.002),np.arange(30,70,.1)]
    a,b,c=w.reshape(3,-1)@np.exp((8.65-L[None,:])*(T[:,None]-1.25))
    lo=np.where(abs(b)<4*c,a-c-b*b/(8*c),a-abs(b)+c)
    print('worst positive:',[(l,lo[(L>=l)&(L<u)].min()) for l,u in [(5.22,9),(9,13),(13,50),(50,2000)]])
    m=np.where(abs(b)<-4*c,a-c-b*b/(8*c),a+abs(b)+c)
    H1=actual(k['v1'])(L)
    H2=actual(k['v2'])(L)
    print('q',k['q'])
    def mx(x,e):
        x=np.where(L>=e,x,-1e20)
        ii=np.argmax(x)
        return x[ii],L[ii]
    q=k['q']
    print('b',mx(m*np.exp(-1.25*3.35)-q[1]*np.exp(-2.75*(L-12)),12.96))
    for H,y in [(1-H1,0),(H1*(1-H2),.25)]:
        n=m*np.exp(-1.25*1.85+y*(L-10.5))*H
        print('d',mx((n-1.e-7)/(1-np.exp(-.3*(L-10.458)))**2,10.45801))
    print('qend',mx(m*np.exp(-1.25*1.85+.5*(L-10.5))*H1*H2,14.35999))
    print('f norm',m.max(),(m*np.exp(-1.25*(L-8.65))).max())
    cost1=3.6e-15*scale*t@w
    cf=smt*scale*w
    print("signed vacuum, tau upper,abs, signed",cost1,-np.minimum(0,cf).sum(),abs(cf).sum(),-cf.sum())
    if save:
        np.savetxt('data/virial_f.txt',w.reshape(3,16),fmt='%.18g')
        for i in ('v1','v2'):np.savetxt('data/virial_'+i+'.txt',k[i],fmt='%.18g')
if __name__=='__main__':
    for k in (1,):
        file=['','14.15_14.2','14.12_14.1'][k]
        fix('tmp/exploration/op2_10.68_'+file+'_0.25.npz',d=.000014,e=.00048,save=True)


