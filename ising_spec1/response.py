"""Arb checks of the normalized mixed transition and Hardy test."""
from subthreshold import a,I,exp,need,arb,arb_poly,ctx,poly,norm1,Y,W,shift
from pathlib import Path
import json
ctx.prec=192
T={s:{int(k):v for k,v in entries.items()} for s,entries in json.loads(Path("response_filters.json").read_text()).items()}
f,r,S,M,J=[poly(T[k]) for k in ('f','r','sq','major','first')]
pa=a('1.55')
A=I('5.32728','5.33659');B=I('8.583','8.6371');D=I('8.54','8.693')
def bound(k,val):
    if k not in hi:hi[k]=a(0)
    hi[k]=hi[k].max(val.upper())
hi={}
def show():
    for k,y in hi.items():print(k,y.upper().str(10),flush=True)
def checks():
    for k,v in T.items():print(k,min(v),max(v),norm1(v).upper().str(10))
    R=r.derivative();F=f.derivative()
    for i in range(53272,53367):
        e=I(i,i+1)/10000;x=exp(-e/40)
        bound('f-1',abs(shift(f,x)-1));bound('fprime',abs(x*shift(F,x)/40))
        bound('1-J',1-shift(J,x))
        bound('r0(A)',abs(shift(r,x)));bound('rprime',abs(x*shift(R,x)/40))
    C=I(-hi['r0(A)'].upper(),hi['r0(A)'].upper())
    def val(h,e):return 1-exp(a('.2')*(h-e))
    def weight(e):return val(A,e)**2
    def filt(e,x):return shift(r,x)-C*exp(a('1.78')*(A-e))*(val(a('9.46'),e)/val(a('9.46'),A))**4
    for i in range(85400,86930):
        e=I(i,i+1)/10000;x=exp(-e/40)
        g=filt(e,x);y=shift(S,x)*weight(e)
        bound('1-rD',1-g);bound('rD',g);bound('d ratio',y/g**2)
        if i>=85829 and i<86372:
            bound('1-rB',1-g);bound('rB',g);bound('b ratio',g**2/y)
    show()
    def batch(start,stop,d):
        for i in range(start,stop,d):
            e=I(i,i+d)/1000;x=exp(-e/40)
            L=(1-exp(a('.25')*(A-e)))*shift(J,x)
            bound('suppression J',e*abs(L))
            bound('tail f',W(a('3.1'),e)*abs(shift(f,x)))
            if i<9110:continue
            v=shift(S,x)*weight(e)
            m=shift(M,x)*weight(e)*val(B,e)*val(D,e)
            g=filt(e,x)
            bound('S neg',-e*v);bound('M gap',e*(Y(4,e)*g**2-m))
            bound('r times W3',W(a('3.1'),e)*abs(g))
            if i<10475:continue
            bound('S pos',e*v);bound('M pos',e*m);bound('r high',W(pa,e)*abs(g))
    for L,U,d in [(8540,9110,2),(9110,10475,1),(10475,16000,1),(16000,40000,5),(40000,160000,25),(160000,500000,250)]:
        batch(L,U,d)
    show()


def final():
    tops={'f-1':'.006','fprime':'1.26','1-J':'.00001','r0(A)':'56','rprime':'11720',
        '1-rD':'.266','rD':'1.564','d ratio':'1.014','1-rB':'.022','rB':'1.279','b ratio':'1.002',
        'suppression J':'2.82e-8','tail f':'.0056','S neg':'.0631','S pos':'.000051',
        'M gap':'.000701','M pos':'.0000053','r times W3':'.101','r high':'.0172'}
    for k,v in tops.items():need(hi[k]<a(v))
    for k,v in zip(['f','r','sq','major','first'],['405','1.54e10','1.115e13','513e6','2.6e7']):
        need(norm1(T[k])<a(v))
    # The coefficient at exponent .05 is small in every table.
    need(max(abs(a(v[2])) for v in T.values())<1)
    for table, d in zip((T[k] for k in ('f','r','sq','major','first')), (38,86,94,70,114)):
        need(min(table)==2 and 3 not in table and max(table)==d)
    z=exp(-25)*(1+a('1.2e13')*exp(-25))
    need(500*exp(a('.5'))*z<a('1e-5'))
    zj=exp(-25)*(a('1e-6')+a('2.6e7')*exp(-25))
    need(abs(a(T['first'][2]))<a('1e-6') and 500*zj<a('2.82e-8'))
    zm=exp(-25)*(a('.001')+a('513e6')*exp(-25))
    need(abs(a(T['major'][2]))<a('.001') and 500*zm<a('1e-8'))
    c=a('9.46')
    n=a('1.78')
    d=exp(a('.2')*(c-a('5.337')))-1
    rc=56*exp(n*a('5.337'))*((1+exp(a('.2')*c))/d)**4
    need(rc<a('1e9'))
    need(11720+56*exp(n*a('.00001'))*((exp(a('.2')*(c-a('5.327')))-1)/d)**4*
          (n+a('.8')*(1+1/d))<12000)
    # J zero at d1. The plane is the side carrying the leading term.
    err=a('2.3e-19');b1=a('.00114')
    ea=((2*b1)*a('2.82e-8')+err*a('2.6e7')*(1+exp(a('.25')*a('5.337'))))/(a('.02056')*a('.249'))
    need(ea<a('1.83e-8'))
    need(a('.25')*a('.99999')*exp(-a('.25e-6'))>a('.249'))
    need(ea*12000<a('.00022'))
    residual=a('.00496')*a('8.54')*exp(-3*(a('8.54')-a('5.337')))+err*exp(3*a('5.337'))
    need(exp(-3*ea)-residual/a('.02056')>a('.999')**2 and 1-2*ea>a('.99999'))
    # Inverse-moment and sum-rule constraints.
    need(a('11.045')*16/225/162<a('.004849'))
    inv=a('.004849')-a('.02056')/a('5.33658')-a('.001915')/a('8.638')
    need(inv<a('.00078'))
    J0=a('.00078')
    h=(1+exp(a('.2')*a('5.337')))**2
    h2=h*(1+exp(a('.2')*a('8.693')))**2
    es=a('.0631')*J0+a('.000051')*b1+err*a('1.115e13')*h
    em=a('.000701')*J0+a('.0000053')*b1+err*a('513e6')*h2
    ratio=((1/a('1.002')-es/(a('.001915')*a('.978')**2))/a('1.014')).sqrt()
    print('alignment, S, M, second ratio',ea,es,em,ratio,flush=True)
    need(es<a('.000089') and em<a('6.36e-7') and ratio>a('.967'))
    # Projection at the intermediate circumference.
    lh=(a('.0224')*Y(pa,a('5.34'))).sqrt()
    fh=a('.0056')*b1.sqrt()
    rh=a('.0172')*b1.sqrt()
    r1=a('.00022')*lh
    r2=a('1.564')*W(pa,a('8.693'))*b1.sqrt()
    ec=a('1.006')*lh*(rh+r1)+fh*(rh+r1+r2)
    ef=405*a('1.64e10')*a('4e-18')
    need(ec<a('.000114') and ef<a('.000027'))
    print('cylinder, transfer',ec,ef,flush=True)
    # Removal of the other end.
    total=0
    need(W(a('3.1'),a('8.638'))*a('1.279')<a('4.19'))
    for m in (1,2,4,8,16):
        p=m*pa
        t=a('.8')*(p-pa)
        d=2*(a('.18')*p+1000/a(9))*exp(-52*p)
        F=a('.00111')*m*a('.0056')**2*exp(-2*a('3.24')*t)+d*(810*exp(a('5.34')*a('.8')*(2*p-pa)))**2
        G=a('.00111')*m*a('4.19')**2+d*a('1.64e10')**2
        loss=(F*G).sqrt()
        if m<16:total+=loss
        else:need(loss<p*exp(-2*p))
    need(2*405*a('1.64e10')*exp(a('5.34')*a('.8')*pa-54*pa)<a('1e-10'))
    need(total<a('.0000271') and total+a('1e-9')<a('.000028'))
    print('first-shell adjustment',total,flush=True)
    # Right hand side starts on the 8w cylinder.
    b=a('8.638');c=a('9.11')
    k=(2*exp(a('.19')*(c-b))-1).acosh()
    beta=(2*exp(a('.19')*c)+1).acosh()
    d=1-exp(-a('.35')*a('3.24'))
    N=a('1.28')*exp(a('.15')*b)*(1+exp(a('.35')*a('5.34')))*(28*beta).cosh()/d/(28*k).cosh()
    need(2*N<exp(78) and a('1.28')*exp(-a('.15')*(c-b))*W(8,c)/d/(28*k).cosh()<a('7.5e-7'))
    need(Y(8,c)<a('1.27')*Y(4,c))
    right=0
    for p in (8,16,32,64,128,256):
        L=(a('1.015')*(a('.023')*Y(p,a('5.34'))).sqrt()+a('.00001'))/a('.985')
        z=a('.00089').sqrt()*a('7.5e-7')*(a(p)/8).sqrt()
        if p==8:z+=(a('1.27')*a('6.36e-7')).sqrt()
        else:z*=exp(-a('.8')*(c-b)*(a(p)/2-8))
        right+=L*(z*z+2*(a('.09')*p+1000/a(9))*exp(-a('4.7')*p)).sqrt()
    need(right<a('.000161') and right+a('3e-9')<a('.000164'))
    print('second-shell adjustment for D_A',right,flush=True)
    loss=a('.000114')+a('.000027')+a('.000028')
    R=pa*a('.092')*a('.99999')*a('.999')*a('.967')-(loss/a('.994')+a('.000164'))/(a('.978')*(a('.02056')*a('.001915')).sqrt())
    print('response ratio',R,flush=True)
    need(R>a('.082'))
def disc():
    pi=arb.pi()
    q=a(25107941039)/50606899200/a('.7247799')**2
    need(q<a('.94448'))
    J=a('.004849')-(a('5.32729')**2*a('.94448')+a('8.583')**2*(1-a('.94448')))*8/675/81
    need(J<a('.000329'))
    def z(y):return (1-(1-y).sqrt())/(1+(1-y).sqrt())
    u=a('1.6213');t=z(((u-1)/(u+1))**2);j=z((u/(1+u))**2)
    O=pi*u/(1+u)**2/(1+j)**2*(1-t*j)**2
    print('p_A, J, z0, weight',q,J,t,O,flush=True)
    need(O>a('.588') and t<a('.01446'))
    for pair in [('1','1.9778'),('1.6083','2.396')]:
        keep=1
        for mass in pair:
            x=z((a(mass)/(1+u))**2)
            keep*=(x-t)/(1-t*x)
        v=t/keep*(a('.000329')/a('.588')/(1-t*t)).sqrt()
        print('upper when poles confined to',pair,v,flush=True)
        need(v<(a('.0712') if pair[0]=='1' else a('.0081')))
if __name__=='__main__':
    checks()
    disc()
    final()
    print('All response bounds passed.')



