from byopt3 import *
src=src.replace('np.arange(12.58,12.95,.02)','np.arange(12.904,M+.015,.01)').replace('e<12.91','e<M+.005').replace('ix=np.arange(12)','ix=np.arange(28)').replace('for i in range(10)','for i in range(24)').replace('np.arange(tail,19,.065)','np.arange(tail,21,.045)').replace('np.arange(10.458,19,.058)','np.arange(10.458,21,.046)').replace('np.arange(pos,17.2,.09)','np.arange(pos,20.6,.06)').replace('.00015*(er+t','1.e-5*(er+t')
src=src.replace('        return res','''        for a,b,ss in [(gs,gs,[2,6,8,10,12,12,14]),(1,D,[5,7,9,13,15]),(gs,C,[5,7,7,9,11,13,13,15])]:
            if A*(a+b)>cut:continue
            r,w=roots_legendre(90);m0=np.arccosh(((cut/A)**2-a*a-b*b)/(2*a*b))
            r=(r+1)*.5*m0;s=np.sin(np.pi/30*np.array(ss))[:,None]
            phase=-2*np.cosh(r)*np.sum(s/(np.sinh(r)**2+s*s),axis=0)
            res+=m0/(2*np.pi*(1+(a==b)))*(phase*w)@integral(A*np.sqrt(a*a+b*b+2*a*b*np.cosh(r)))
            if a==b:res-=integral(2*A*a)[0]/4
        return res''')
exec(src)
b01,d01=485,233
def test(m,cut,tag,h=0.6,**kw):
    global v1,v2,G1,G2
    v1,v2=sig((cut-h,cut-h-.09))
    from try8lp import G1,G2
    import byopt3;byopt3.v1,byopt3.v2=v1,v2;byopt3.poscut=lambda v,t,x,lower:[]
    do(m,T=1.03+np.arange(16)*.16,nx=8,dx=.205,eps=1.,cut=cut,tail=cut-.54,top=1,pos=13.86,save='bgy'+tag,**kw)
if __name__=='__main__':
 for i,(m,cut) in enumerate([(13.2,18.22),(13.7,18.8),(14.4,19.5),(15.14,20.36),(15.14,18.1)]):
    print('TRY',m,cut,flush=True)
    test(m,cut,str(i))

