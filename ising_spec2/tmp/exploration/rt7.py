from rt6 import *
src=src.replace('280,70,tmin','b01,d01,tmin').replace('np.arange(pos,16,.08)','np.arange(pos,17.2,.09)').replace('np.arange(11.834,15.80,.065)','np.arange(11.834,14.2,.08)').replace("1.75-tmin","1.93-tmin").replace('15000*top','14000*top')
src=src.replace("w=np.arange(15)*np.pi/14","w=np.arange(14)*np.pi/13").replace(",15)",",14)")
src=src.replace("val=-tau0",'''ix=np.arange(12)
    abc=np.stack(np.meshgrid(ix,ix,ix),axis=3).reshape(-1,3)
    E3=c[abc].sum(1)
    abc=abc[E3<=tail]; E3=c[abc].sum(1)
    d3=W[abc].prod(1)
    v3=(np.exp((9-E3[:,None])*t)*np.prod(np.cos(p[abc][:,:,None]*x),axis=1))
    val=d3@v3/3-tau0''')
src=src.replace("constr(full(f)-J[n:n+K])",'''for i in range(10):
            f[i]+=d3[abc[:,0]==i]@v3[abc[:,0]==i]*np.expm1(-t*r*half[i])/W[i]
        constr(full(f)-J[n:n+K])''')
src=src.replace('eps*np.exp(9*t)*er*.028','eps*np.exp(9*t)*er*.028')
exec(src)
if __name__=='__main__':
 slope=2.
 for b0 in [(16.87,16.55),(16.43,16.48)]:
    sig(b0)
    from try8lp import G1,G2
    for t0,b01,d01 in [(.96,750,400),(1.08,360,128),(1.23,240,53)]:
        for dx,nx in [(.217,8)]:
            print('params',b0,t0,dx,flush=True)
            do(12.906,T=np.arange(t0,3.56,.16),nx=nx,dx=dx,eps=.48,cut=17.13,tail=16.8,top=1,pos=13.85,save='rt7_'+str((b0[0],t0,dx)))

