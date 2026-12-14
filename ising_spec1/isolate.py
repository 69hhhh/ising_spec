"""Arb estimates for the A-to-B coefficient in isolate.tex."""
from subthreshold import a,I,exp,w,shift,need,arb,arb_poly,ctx,poly,Y,W,f,g,G,F,norm1
ctx.prec=208
R={2:'0.3477630284605037758',4:'-29.81132283349028',6:'998.0549404625621719',8:'-21077.73286972851565',
 10:'318022.3933247759705',12:'-3353852.812270754948',14:'23961315.75222463906',16:'-113431319.4053756595',
 18:'341009843.5308613777',20:'-569850396.3597356081',22:'219440652.741301477',24:'903739243.9009518623',
 26:'-1237001638.002331495',28:'-128840929.7419856191',32:'2004392440.570500612',36:'-2699242899.332477093',
 44:'3791489421.712851048',52:'-6801648291.221668243',62:'10860781451.25098991',76:'-17826321576.89250565',
 100:'48270518804.42625427'}
r=poly(R)
P0=a('1.55');s=w-a('.7')
A=I('5.32729','5.33658')
def ranges():
    grid=range(53272,53368)
    v=arb(0);d=arb(0)
    for i in grid:
        E=I(i,i+1)/10000; x=exp(-E/40)
        v=v.max(abs(shift(r,x)))
        d=d.max(abs(shift(r.derivative(),x)*x/40))
    print('r0 near A and derivative',v.upper(),d.upper())
    need(v<a('.113') and d<a('47.3') and d+a('2.5')*v*exp(a('.03'))<48)
    a0=I(-v.upper(),v.upper())
    need(norm1(R)+v.upper()*exp(a('2.5')*a('5.34'))<a('9.6e10'))
    def fun(E):
        x=exp(-E/40)
        G=shift(g,x)+I('-.42','.42')*shift(f,x)*exp(a('.8')*(A-E))
        R=shift(r,x)-a0*exp(a('2.5')*(A-E))
        return G,R
    bot=a(5);top=a(0);cap=a(0)
    for i in range(85400,86930):
        E=I(i,i+1)/10000; G,T=fun(E)
        need(T>0)
        bot=bot.min(G/T);top=top.max(G/T)
        if i>=85829 and i<86371:cap=cap.max(T)
    print('gamma bounds, r(B) upper',bot.lower(),top.upper(),cap.upper(),flush=True)
    need(bot>a('.74') and top<a('1.25') and cap<a('1.264'))
    gam=I(bot.lower(),top.upper())
    def check(l,h,step,P,mode):
        B=arb(0)
        for i in range(l,h,step):
            E=I(i,i+step)/1000; G,T=fun(E)
            if mode==0:V=T
            if mode==1:V=G-gam*T
            if mode==2:V=G
            B=B.max(abs(V)*W(P,E))
        print(l,h,P,mode,B.upper(),flush=True)
        return B.upper()
    need(check(8583,9110,1,a('3.1'),1)<a('1.76'))
    need(check(8583,9110,1,2,2)<a('3.35'))
    for P,mode,l in [(4,0,9110),(P0,1,10475),(a('3.1'),1,9110),(2,2,9110)]:
        for u,v,h in [(l,16000,1),(16000,40000,4),(40000,150000,20),(150000,500000,500)]:
            need(check(u,v,h,P,mode)<a({4:'.0687',1.55:'.0187',3.1:'1.76',2:'3.35'}[float(P)]))



    need(2*500*exp(-a('.049')*500)*(1+a('1.21e11')*exp(-a('.025')*500))<a('.0187'))



def thermal():
    p=P0; Z=a('2.15e-19')
    X=a('6.8e-13')**p
    need(exp(s*p*p*a('1.1e-24'))*(1+X)**p-1<Z)
    # S_{P0 w}(P0 s) via F(P0 s) and S_{P0 s}(w).
    need(exp(p/2*((1+X).log()+s*p*a('1.1e-24')))*
         (1+(exp(s*p*a('3.6e-15'))*(1+X)-1)**p)-1<Z)
    need(Z<exp(-a('4.8')*p*s))
    need(exp(a('.0164')*p)*a('2.13')/(2*(1-exp(-6)))<a('1.11')**2)
    for n,rad in [(2,'.043'),(3,'.065')]:
        r=a(rad); c=a('3.52'); k=a('1.11')
        L=k/(1-r*(a('.5')+c/a('4.8'))-a('1.6')*r*r/a('4.8'))
        need(L*k<a('1.6'))
        v=(c-Z.log()/2/s/p)*p*w*r/n
        J=sum(exp(v*(arb.pi()*i/4096).cos()) for i in range(2048))/2048
        Q=Z**(w/s)*exp(w*p*(L*k+L**2)*r*r)
        need(Q*exp(n*v)<a('1e-10'))
        err=a('1.00000001')*Q*(J*n/(w*r))**n/p+2000*p**2*Z**((2*w-a('3.1'))/s)
        print('First thermal comparison',n,err,flush=True)
        need(err<(a('2.1e-19') if n==2 else a('4.0e-18')))
    # a_{2P} <= 2.1 a_P^2 along the new dyadic sequence
    need(a('2.1')*Z<a('4.6e-19'))
    need((a('4.6e-19')**(1/p))<exp(-a('27.2')))
    need(a('4.8')*s<a('27.2'))
    need(2*exp(-a('27.2')*2*p*(w/s-1))<a('.005'))
    need(a('2.1')*(1-a('.005'))>2+a('1e-12'))
    need(exp(a('.0164')*a('12.4'))*a('2.13')/(2*(1-exp(-6)))<a('1.15')**2)
    for j in [1,2,3,4]:
        P=p*2**j
        r0=(a('.075') if j<4 else a('.03'))
        r=r0/P
        c=a('3.5')+a('.01')*P
        if j<4:
            L=a('1.15')/(1-r*(a('.5')+c/a('4.8'))-a('1.5')*r*r/a('4.8'))
            need(L<a('1.3') and L*a('1.15')<a('1.5'))
            eta=c*r+a('3.5')*r*r
        else:
            need(2*r*c<a('.011') and r*(a('2.4')+c)<a('4.8')-2*r*c)
            eta=4*r*c
        Q=exp(P*w*(eta-a('27.2')*(1-r/2)/s))
        if j==4:need(Q<exp(-30*P))
        e=2000*P**2*exp(-a('27.2')*(2*w-a('3.1'))*P/s)
        for n in [2,3]:
            loss=e+a('1.00001')*Q*(n/(w*r))**n/P
            print('Higher thermal comparison',j,n,loss,flush=True)
            need(loss<exp(-27*P))
    need(2*exp(-27*2*p)<a('1e-20'))

def spectral():
    # Matrix overlaps from twist_charge.py, all arithmetic on the realification.
    z=a('1e-8')+a('.133')*a('.00219').sqrt()+a('.1962')*a('1.04e-11').sqrt()
    q=(a('.9716')*a('.99781').sqrt()-z)**2
    need(q*a('5.32729')**3*8/675/81>a('.02056'))
    need(a('5.33658')**3*8/675/81<a('.0223'))
    j=a('.004955')-a('.02056')/a('5.33658')
    need(j<a('.00111') and j-a('.001915')/a('8.638')<a('.00089'))
    # Align d_1 to A, double zero near the second level.
    mx=arb(0)
    for l,h in [(8540,8693),(9110,20000)]:
        for i in range(l,h):
            E=I(i,i+1)/1000
            y=1-exp(-a('.30')*(E-a('8.61')))
            mx=mx.max(E*exp(-3*(E-a('5.337')))*y*y)
    need(20*exp(-3*(20-a('5.337')))<mx and mx<a('2.3e-6'))
    den=a('.02056')*a('.35')*(exp(a('.3')*a('3.27'))-1)**2
    need(a('.36')*exp(-a('.36')*a('.05'))>a('.35'))
    err=a('2.3e-19')*exp(3*a('5.337'))*(1+exp(a('.36')*a('5.376')))*(1+exp(a('.3')*a('8.61')))**2
    delta=((a('.00111')+a('.00496'))*mx+err)/den
    print('First alignment',delta,flush=True)
    need(delta<a('1e-6'))
    need((32+a('1.25')*48)*delta<a('.00010'))
    # k_{P0}(3) yields both sides for the first atom.
    r0=a('2.3e-19')*exp(3*a('5.337'))
    loss=a('.00496')*a('8.54')*exp(-3*(a('8.54')-a('5.337')))
    l=a('.02056')*exp(-a('.000003'))-r0-loss
    h=a('.0223')*exp(a('.000003'))+r0+loss
    print('Mass of first atom on intermediate circle',l,h,flush=True)
    need(l>a('.0205') and h<a('.0224') and a('.00496')-l/a('5.337')<a('.00114'))



def radius(P):
    return a('.09')*P+1000/a(9)
def costs():
    J=a('.00111')
    h=a('.026')
    need(h*h*Y(a('3.1'),a('8.583'))<a('.0272')**2*Y(2,a('8.583')))
    sumg=sumh=a(0)
    for m in [1,2,4,8]:
        for base,cap,unorm in [(a(1),a('3.35'),a(143000)),(P0,a('1.76'),a('1.21e11'))]:
            p=base*m
            tau=a('.8')*(p-base)
            hc=h if base< a('1.1') else a('.0272')
            A1=J*hc*hc*m*exp(-2*a('3.24')*tau)
            A2=2*radius(2*p)*(296*exp(a('5.34')*a('.8')*(2*p-base)))**2*exp(-52*p)
            B=J*cap**2*m+2*radius(2*p)*unorm**2*exp(-52*p)
            if base< a('1.1'):sumg+=((A1+A2)*B).sqrt()
            else:sumh+=((A1+A2)*B).sqrt()
    need(sumg<a('.0001114') and sumh<a('.000056'))
    for base in [a(1),P0]:
        p=16*base
        A1=J*a('.0272')**2*p*exp(-2*a('3.24')*a('.8')*(p-base))
        A2=2*radius(2*p)*(296*exp(a('5.34')*a('.8')*(2*p-base)))**2*exp(-52*p)
        B=J*a('3.35')**2*p+2*radius(2*p)*a('1.21e11')**2*exp(-52*p)
        need(((A1+A2)*B).sqrt()<p*exp(-2*p))
    need(2*16*exp(-32)<a('1e-9'))
    G=a('.001349')*a('.985')*a('.976')-a('.0000555')-a('.0001023')-a('.0002561')-sumg-a('2e-9')
    need(G>a('.000771'))
    p=P0
    F0=(a('.0224')*a('1.015')**2*Y(p,a('5.34'))+a('.00114')*h*h).sqrt()
    H0=(a('.0224')*Y(p,a('5.34'))*a('.00010')**2+a('.00114')*a('.0187')**2).sqrt()
    fee=148*a('1.21e11')*a('4e-18')
    need(148*exp(a('5.34')*a('.8')*p)*a('1.21e11')*2*exp(-27*2*p)<a('1e-10'))
    need(F0*H0<a('.000083') and fee<a('.000072'))
    print('Left corrections, initial and switch:',sumg,sumh,F0*H0,fee,flush=True)
    need(F0*H0+fee+sumh+a('2e-9')<a('.000211'))
    # Exponential Chebyshev interpolant at B.
    b=a('8.638');c=a('9.11')
    kappa=(2*exp(a('.19')*(c-b))-1).acosh()
    beta=(2*exp(a('.19')*c)+1).acosh()
    d=1-exp(-a('.35')*a('3.24'))
    N=a('1.264')*exp(a('.15')*b)*(1+exp(a('.35')*a('5.34')))*(13*beta).cosh()/d/(13*kappa).cosh()
    need(N+a('9.6e10')<exp(38))
    bound=a('1.264')*exp(-a('.15')*(c-b))*W(4,c)/d/(13*kappa).cosh()
    print('Chebyshev log norm, tail bound',N.log(),bound,flush=True)
    need(bound<a('.0049') and 1/c+a('.0005')<a('.15'))
    need(2*N*exp(a('3.2')*b)<exp(a('10.65')*8) and a('.8')*b<a('10.65'))
    cost=a(0)
    for p in [4,8,16,32,64,128]:
        cap=38 if p==4 else a('10.65')*p
        v=a('.0687')+a('.0049') if p==4 else a('.0049')*(a(p)/4).sqrt()*exp(-a('.8')*(c-b)*(a(p)/2-4))
        L=a('1.015')*(a('.023')*Y(p,a('5.34'))).sqrt()+a('.00001')
        Z=(a('.00089')*v**2+2*radius(p)*exp(2*cap-26*p)).sqrt()
        cost+=L*Z
        print('Right correction',p,L*Z,flush=True)
    p=256
    need(a('.8')*(c-b)/2>a('.18') and 26-2*a('10.65')>4)
    need(a('1.015')*(a('.023')*Y(p,a('5.34'))).sqrt()+a('.00001')<a('.05')*a(p).sqrt())
    need(a('.0049')*exp(a('3.2')*(c-b))/2<a('.012'))
    need(radius(p)<p and 2*p*exp(-a('.18')*p)<a('1e-10'))
    need(cost+a('2e-9')<a('.000383'))
    lower=(a('.000771')-a('.000211')-a('1.25')*a('.000383'))/(a('1.25')*a('1.015')*a('1.264'))
    print('Bound for a_B',lower,flush=True)
    need(lower>a('.000050'))
if __name__=='__main__':
    spectral()
    thermal()
    costs()
    ranges()
    print('All scalar comparisons passed.',flush=True)




