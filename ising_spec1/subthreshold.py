"""Finite comparisons for subthreshold.tex. Uses the earlier cylinder enclosures."""
from transition_bounds import a,I,exp,w,shift,need,arb,arb_poly,ctx,poly
ctx.prec=224
F={2:'-0.118661452506',3:'0.570998977704',5:'-1.655118612457',9:'4.919973698582',16:'-16.698120851552',30:'36.499405445489',31:'86.593715805869'}
G={2:'0.098597761743',3:'8.812756919830',4:'-142.449477365303',5:'725.461757032061',6:'-1333.625729005393',8:'1873.076074337258',11:'-3126.189584383787',15:'5018.209422577931',22:'-11059.591882620256',31:'28302.588922647094',47:'-86043.568496110995'}
D={2:'-0.022644918867',3:'0.502222285469',4:'-1.780967059486',5:'-29.091152683759',6:'299.199002013765',7:'-1101.985367175361',8:'1627.772498840922',10:'-1825.362871418619',13:'3219.738711925198',16:'-4918.616131776906',21:'8048.455246006289',27:'-15683.500489680591',35:'32871.616032611055',45:'-38343.991180753226',46:'-29388.079116566219',47:'-2953.426137148283',66:'380950.866100445681',69:'10619.147414841884',70:'26650.631148178265'}
f,g,j=map(poly,[F,G,D])
co=list(map(a,['10.917657707986974','-14.283697646899888','8.47843260278083','-4.330334559088814','1.925755234912989','-0.6598789049205028','0.09631755880826322']))
def norm1(T):return sum(abs(a(x)) for x in T.values())
def Y(P,E):return a('.09')*P+1000*(E/1000).sinh()/9
def W(P,E):return (E*Y(P,E)).sqrt()
def span():
    for s in range(8330,160000,5):yield I(s,s+5)/1000
    for s in range(160,500):yield I(s,s+1)

m=a('8.33');C=a('10.55');t=a('.15');h=t;d=4*t;r=exp(-t*(C-m))
def pref(E,A):return exp(-h*(E-m))*(1-exp(-d*(E-A)))
def qpoly():
    x=arb_poly([a('.5')-r,a('.5')])*(1/(1-r))
    y=2*x-1
    P=[arb_poly([1]),y]
    while len(P)<len(co):P.append(2*y*P[-1]-P[-2])
    z=arb_poly([a(".5"),a(".5")])
    return z*(1-exp(d*(a("5.335")-m))*z**4)*x**3*sum(b*poly0 for b,poly0 in zip(co,P))
def fourier(N=1000):
    from math import comb
    theta=(2*r-1).acos()
    y=qpoly()
    # y(cos v) = sum_{j=-14}^14 b_j exp(ijv)
    b={i:sum(y[k]*comb(k,(k-i)//2)/2**k for k in range(abs(i),15,2)) for i in range(-14,15)}
    c=[sum(b[j]*((theta*(k+j)).sin()/(k+j) if k+j else theta) for j in b)*2/arb.pi() for k in range(N+1)]
    c[0]/=2
    M=a(0)
    for i in range(3,15):
        re=sum(b[j]*(j**i)*(theta*j).cos() for j in b)
        im=sum(b[j]*(j**i)*(theta*j).sin() for j in b)
        M+=(re**2+im**2).sqrt()/N**(i-3)
    M+=sum(abs(b[j]) for j in b)*14**15/N**12/(1-a(14)/N)
    return c,2*M/arb.pi()
def thermal():
    from ratio_cylinders import getHV,schur,diag
    ctx.prec=224
    b=a('.70');s=w-b;D0=2*w
    for scale,bound in [('.8','-.0722'),('1','-.0995'),('1.2','-.1279')]:
        g0=9*(b/w)**(a(15)/8)*a(scale)
        gf=float(g0)
        need(abs(arb(gf)-g0)<a('1e-14'))
        H,V=getHV(12,0,20,gf)
        q=diag(H-schur(12,0,20,7,gf))[0]
        need(q[0]-.000501>float(bound) and q[1]>.192 and len(q)<1000)
        if scale=='1':need(diag(H)[0][0]+.000001<-.09894)
        need((a('.191')-a(bound))*w/b>2.30)
        need((a('.93')-a('1.5')*g0)*w/b>5)
        need(2*exp(1/a('.2').sinh()+D0*w/b*(a('1.5')*g0-a('.93'))+a('.4'))+1000*exp(-D0*a('2.30'))<a('1e-8'))
    u=w/b*w/(9*b*a('.2'))
    mm=u*(a('.09894')-a('.0722'))-a('1e-7')
    mp=u*(a('.1279')-a('.09894'))+a('1e-7')
    print('Short-torus mean',mm,mp)
    need(mm>a('1.19') and mp<a('1.32'))
    M=a('1.27')
    need(a('1.01')*arb.pi()**a('-.25')*a('.375').gamma()/a('.875').gamma()*b**a('.75')<M)
    r0=a('1.62');k=a('1.04')
    need(r0*M/(2*(1-exp(-5*b)))<k*k)
    da=a('.35');c=a('2.20')
    need(da*r0.log()/b+M/(2*da)+a('.12')<c)
    X=arb(0)
    with open('tmp/shell_bands.txt') as fp:
        for line in fp:
            l,_,cnt=map(int,line.split())
            X+=cnt*exp(-s*l/10000)
    X+=2*exp(1/a('.2').sinh()+s*a('2.51')-16*(a('.93')*s-a('.4')))
    Z=a('6.8e-13')
    need(exp(2*s*a('3.6e-15'))*(1+X)**2-1<Z)
    for n,rad in [(2,'.087'),(3,'.13')]:
        rad=a(rad)
        L=k/(1-rad*(da+c/5)-a('1.6')*rad*rad/5)
        need(L*k<a('1.6'))
        v=w*(c-Z.log()*da/s)*rad/n
        J=sum(exp(v*(arb.pi()*i/4096).cos()) for i in range(2048))/2048
        Q=Z**(w/s)*exp(w*(L*k+L**2)*rad*rad)
        need(Q*exp(n*v)<a('1e-10'))
        err=(n/(rad*w))**n*Q*J**n*a('1.00000001')+2000*Z**((2*w-a('3.1'))/s)
        print('First dyadic error',n,err)
        need(err<(a('1.35e-12') if n==2 else a('1.21e-11')))

def low():
    need(norm1(F)<148 and norm1(D)<559000 and norm1(G)+a('.42')*148*exp(a('.8')*a('5.34'))<143000)
    hi=a('5.35');lo=a('5.322')
    delta=a('.325')
    for i in range(5322,5350):
        E=I(i,i+1)/1000;z=exp(-E/40)
        need(shift(j,z)*delta*exp(-hi*delta)>a('.94'))
        need(abs(shift(f,z)-1)<a('.015'))
        if i<5340:need(abs(shift(g,z))<a('.42')*a('.985'))
        need(abs(shift(g.derivative(),z)*z/40)+a('.42')*(abs(shift(f.derivative(),z)*z/40)+a('.8')*abs(shift(f,z)))*exp(a('.8')*(hi-E))<32)
    for i in range(8617,8649):
        E=I(i,i+1)/1000;z=exp(-E/40)
        need(abs(shift(f,z))<a('.00036'))
        need(abs(shift(g,z)-1)+a('.42')*abs(shift(f,z))<a('.024'))
    sup=[arb(0)]*5
    cc=fourier(16)[0]
    base=arb_poly([0,1]);p0=arb_poly([1]);p1=base
    p=cc[0]*p0+cc[1]*p1
    for k in range(2,16):
        p0,p1=p1,2*base*p1-p0
        p+=cc[k]*p1
    for E in span():
        z=exp(-E/40)
        a0=abs(shift(f,z));b0=abs(shift(g,z))+a('.42')*a0*exp(a('.8')*(hi-E))
        sup[0]=sup[0].max(E*abs(shift(j,z))*abs(exp(-delta*lo)-exp(-delta*E)))
        sup[1]=sup[1].max(W(2,E)*a0)
        sup[2]=sup[2].max(W(2,E)*b0)
        if E>=a('10.539'):sup[3]=sup[3].max(W(1,E)*b0)
        A=I('5.322','5.34')
        # Expand jointly at midpoint, since the leading low-energy terms cancel.
        if E<a('15.01'):
            x=arb_poly([z.mid(),1]);X=exp(t*m)*x**6
            r0=g(x)-X*(1-exp(d*(A-m))*X**4)*p(2*X-1)
            val=abs(r0(z-z.mid()))
        else:val=abs(shift(g,z)-pref(E,A)*shift(p,2*exp(-t*(E-m))-1))
        sup[4]=sup[4].max(W(4,E)*(val+a('.42')*a0*exp(a('.8')*(hi-E))))
    print('Uniform envelopes',[float(v.upper()) for v in sup],flush=True)
    print('A alignment', (a('.00322')*sup[0]+norm1(D)*a('1.36e-12')*(1+exp(-delta*lo)))/(a('.0179')*a('.94')))



    need(sup[0]<a('.000267') and sup[1]<a('.026') and sup[2]<a('4.58') and sup[3]<a('.0473') and sup[4]<a('.0575'))
    need((1+600000*exp(-a(".025")*500))*500*exp(-a(".049")*500)<a(".00001"))
    need((a('.00322')*a('.000267')+559000*a('1.36e-12')*(1+exp(-delta*lo)))/(a('.0179')*a('.94'))<a('.000105'))
    need(a('.151')**2*exp(a('1.8')*a('.000105'))+a('.00161')*m*exp(-a('1.8')*(m-a('5.34')))+a('1.36e-12')*exp(a('1.8')*a('5.34'))<a('.023'))

def cost():
    J=a('.001082')
    x,y=a('.151'),a('.068')
    F1,F2,G1,G2=map(a,['1.015','.00036','.00336','1.024'])
    z=a('.001349')*a('.985')*a('.976')
    diag=x*x*F1*G1*a('.69')+y*y*F2*G2*a('1.06')+x*y*F2*G1*a('.21')
    U=a('.026')*J.sqrt();V=a('.0473')*J.sqrt()
    tail=a('.31')*x*(F1*V+G1*U)+a('.45')*y*(F2*V+G2*U)+U*V
    jump=a('1.21e-11')*148*143000
    print('signal, diagonal, high, change',z,diag,tail,jump)
    total=a(0)
    for P in [1,2,4,8]:
        # shift at circumference 2P. Both f and g vanish in the difference at A.
        J2=a('.00161')*a('.026')**2*P*exp(-2*a('.8')*a('2.99')*(P-1))
        J2+=(a('.18')*P+1000/a(9))*(296*exp(a('.8')*a('5.34')*(2*P-1)))**2*2*exp(-26*2*P)
        v=a('.00161')*a('4.58')**2*P+2*(a('.18')*P+1000/a(9))*143000**2*exp(-52*P)
        total+=(J2*v).sqrt()
        print('left adjustment',P,(J2*v).sqrt())
    print('Left lower',z-diag-tail-jump-total-a('2e-9'))
    print('sum left',total)
    cc,M=fourier(960)
    need(M<480 and sum(map(abs,cc))+160/a(960)**3<2)
    beta=(1+2*exp(m*t)).acosh()
    v=exp(h*m)*(1+exp(d*a('5.34')))
    need(v<90 and beta*15/4<a('10.38'))
    S=a(0)
    for P in [4,8,16,32,64,128,256]:
        n=15*P//4
        l=v*sum(abs(cc[k])*(beta*k).cosh() for k in range(n+1))+143000
        cap=38 if P==4 else a('10.65')*P
        need(l<exp(cap))
        b=a('.0575') if P==4 else W(P,m)*sum(map(abs,cc[n//2+1:n+1]))
        left=a('1.015')*(a('.023')*Y(P,a('5.34'))).sqrt()+a('.00001')
        right=(a('.00161')*b*b+2*(a('.09')*P+1000/a(9))*exp(2*cap-26*P)).sqrt()
        print('P right approximation',P,float(b),float(left*right))
        S+=left*right
    print('First right corrections',S)


    need(z-diag-tail-jump-total-a('2e-9')>a('.000655'))
    need(diag<a('.0000555') and tail<a('.0001023') and total<a('.0002274') and jump<a('.0002561'))
    need(S<a('.000610'))
    need(2*90*exp(-a('.27')*32)<1)
    need(1/m+a('.0005')<t)
    need(W(512,m)<a('.88')*a(512).sqrt())
    need(a('.88')*160/a('1.875')**3<22)
    need(a('1.015')*(a('.023')*Y(512,a('5.34'))).sqrt()+a('.00001')<a('.048')*a(512).sqrt())
    need(a('.00161').sqrt()*22<a('.89'))
    need(a('.048')*a('.9')*4/(3*512**2)<a('.00000023'))
    need(a('.000655')-a('.000610')-a('.00000023')-a('1e-9')>a('1.015')*a('.000044'))
    for P in [4,8,16,32]:
        tau=a('.8')*(P-1)
        A0=a('.00161')*a('.026')**2*P*exp(-2*a('2.99')*tau)
        R0=2*(a('.18')*P+1000/a(9))*(296*exp(a('.8')*a('5.34')*(2*P-1)))**2*exp(-52*P)
        R1=2*(a('.09')*P+1000/a(9))*(148*exp(a('5.34')*tau))**2*exp(-26*P)
        need((A0+R0+R1).sqrt()<a('.0011')*a(P).sqrt()*exp(-a('2.39')*(P-1)))
    need(a('.0011')*2*exp(-a('2.39')*3)*(1+a('1.42')*a('1.001'))<a('.00001'))
    need(148*exp(a('5.34')*a('.8'))*143000*a('2.2e-23')<a('1e-12'))
    need(2*148*exp((-27+a('10.65')+a('4.272'))*4)<a('1e-16'))
    need(2*16*exp(-a('2.39')*15)<a('1e-9'))
    # Strict positivity of the polynomial decorating the cubic cutoff.
    B=arb_poly([0,1])
    T=[arb_poly([1]),B]
    while len(T)<len(co):T.append(2*B*T[-1]-T[-2])
    P0=sum(b*v for b,v in zip(co,T))
    for i in range(-1000,1000):
        need(shift(P0,I(i,i+1)/1000)>2)
    print('Weighted sum of subthreshold coefficients > 0.000044')
    print('All finite comparisons passed.')

if __name__=='__main__':
    thermal()
    low()
    cost()

