"""Scalar comparisons for the zero-spatial-momentum three-point test.
Requires the earlier pressure, cylinder and mass bounds as in transition.tex.
"""
from virasoro import need
from flint import arb,arb_poly,ctx
ctx.prec=160
def a(x):
    return x if isinstance(x,arb) else arb(str(x))
def exp(x):return a(x).exp()
def I(l,r):return a(l).union(a(r))
def shift(p,x):return p(arb_poly([x.mid(),1]))(x-x.mid())
w=2*arb.pi()
def pressure():
    r=a(16)/15
    m0=a('11.033')/9*(1-(a('8.8')/9)**r)*45-a('1e-8')
    need(m0>a('1.30') and r*a('11.045')/9<a('1.31'))
    need(a('1.31')-a('11.033')/9+1/a(216)<a('.09'))
    need((2**r-1)*a('11.045')/9-a('1.30')<a('.09'))
    need(2*(a('11.045')+a('.0164')/a('1.25'))/9<a('2.5'))
    need(a('1.8')*a('1.25')**a('.75')<a('2.13'))
    need(a('1.31')+a('2.13')+a('.0164')/a('2.50')<a('3.51'))
    # Inverse moment obtained by the backwards pressure difference at g=9.
    J=a('11.045')*(1-2*(a('8.9')/9)**r+(a('8.8')/9)**r)/a('.02')+a('3e-10')
    print('Pressure inverse moment bound',J)
    need(J<a('.00496'))
def thermal():
    Y=a('7.3e-13');S=w-a('.7')
    need(exp(a('.0164')*8)*a('2.13')/(2*(1-exp(-a('1.25')*5)))<a('1.23'))
    K=a('1.11');L=a('1.3');r=a('.075')
    den=1-r*(a('.5')+a('3.58')/5)-a('1.5')*r*r/5
    need(K/den<L and K*L<a('1.5') and L*L+a('1.5')<a('3.5'))
    need(2**(w/S)<a('2.3'))
    for P in [1,2,4,8,16,32]:
        r=(a('.075') if P<16 else a('.03'))/P
        c=a('3.5')+a('.01')*P
        Z=(a('2.1')*Y)**P/a('2.1')
        Q=exp(w*P*(r*c+a('3.5')*r*r if P<16 else 4*r*c))*Z**((1-r/2)*w/S)
        # Sum the two rotated contributions and the two unrotated errors.
        Qsum=Q*(1+2*Q)
        Z0=Z**((2*w-a('3.1'))/S)
        Z1=Z**((2*w-a('.1'))/S)
        cub=27*Qsum/(P*w**3*r**3)+2000*P**2*Z0
        sq=4*Qsum/(P*w**2*r**2)+500*P*Z0
        print('thermal bounds',P,sq,cub)
        need(Z1<Z0)
        need(cub<(a('1.11e-10') if P==1 else a('2.2e-23') if P==2 else exp(-27*P)))
        if P>1:need(sq<exp(-26*P))
    need(4*(a('3.5')/16+a('.01'))*a('.03')*w<a('.19'))
    need(exp(a('.19'))*(a('2.1')*Y)**((1-a('.03')/32)*w/S)<exp(-30))
    need(27*2*16**2/(w*a('.03'))**3 <exp(16))
    need((a('2.1')*Y)**((2*w-a('3.1'))/S)<exp(-45))

def first_gap():
    A=a('5.322');D=a('5.35')
    m=(a('.138')**2*exp(-a('1.8')*D)-a('3.81e-12')-a('.004955')*a('8.33')*exp(-a('1.8')*a('8.33')))*exp(a('1.8')*A)
    need(m>a('.0179'))
    J=a('.004955')-a('.0179')/D
    need(J<a('.00161'))
    h=a('.30');t=a('1.20')
    s=exp(-h*a('8.65')); y=exp(-h*A)
    top=40*exp(-40*t)*s**2*y
    for i in range(8330,40000):
        e=a(i)/1000;x=exp(-h*e);v=exp(-h*(i+1)/1000)
        top=top.max(e*exp(-e*t)*(y-v)*((x-s)*(x-s)).max((v-s)*(v-s)))
    dev=(J*top+a('3.81e-12')*(1+s)**2*(1+y))/(m*exp(-t*D)*(exp(-D*h)-s)**2*h*exp(-h*D))
    print('A weight and gap difference',m,dev)
    need(dev<a('.00056'))
F={2:'0.0154787561',3:'0.2956793235',4:'-0.9106046205',8:'3.2934129561',14:'-11.1098270263',29:'91.3275033902'}
G={2:'-1.7891945847',3:'31.7488040919',4:'-172.0238209591',5:'320.0280795194',7:'-397.5072961193',11:'754.4324369856',16:'-1563.0760792106',25:'4042.2244485963',41:'-14231.4599304452'}
def poly(T):return arb_poly([a(T.get(i,0)) for i in range(max(T)+1)])
f,g=poly(F),poly(G)
def filters():
    need(sum(abs(a(c)) for c in F.values())<107)
    need(sum(abs(a(c)) for c in G.values())+a('.2')*107<21600)
    for i in range(5322,5350):
        x=exp(-I(i,i+1)/40000)
        need(shift(f,x)>a('.986') and shift(f,x)<a('1.014') and abs(shift(g,x))<a('.19'))
        need(abs(x*shift(f.derivative(),x)/40)<1 and abs(x*shift(g.derivative(),x)/40)<a('13.5'))
    for i in range(8617,8650):
        x=exp(-I(i,i+1)/40000)
        need(abs(shift(f,x))<a('.0005'))
        need(shift(g,x)>a('.981') and shift(g,x)<a('1.019'))
    top=a(0);hi=a(0)
    for i in range(8330,140000,5):
        E=I(i,i+5)/1000
        x=exp(-E/40)
        y=a('.18')+1000*(E/1000).sinh()/9
        b=abs(shift(f,x))
        top=top.max((E*y).sqrt()*b)
        if i>=10540:
            hi=hi.max((E*y).sqrt()*(abs(shift(g,x))+a('.2')*b))
    print('weighted envelopes',top,hi)
    need(top<a('.041') and hi<a('.126'))
    for i in range(140,500):
        E=I(i,i+1)
        x=exp(-E/40)
        w0=(E*(a('.18')+1000*(E/1000).sinh()/9)).sqrt()
        need(abs(shift(f,x))*w0<a('.041') and abs(shift(g,x))*w0<a('.117'))
    need(21600*500*exp(-a('.049')*500)<a('.001'))
def result():
    J=a('.004954')-a('.138')**2/a('5.35')-a('.052')**2/a('8.65')
    need(J<a('.001082'))
    need(a('13.7')*a('.00056')<a('.0077'))
    need(a('.19')/a('.986')<a('.2'))
    x,y=a('.151'),a('.068')
    F1,F2,G1,G2=map(a,['1.014','.0005','.0077','1.02'])
    z=a('.001349')*a('.986')*a('.980')
    diag=x*x*F1*G1*a('.69')+y*y*F2*G2*a('1.06')+x*y*F2*G1*a('.21')
    A=a('.041')*J.sqrt();B=a('.126')*J.sqrt()
    hi=a('.31')*x*(F1*B+G1*A)+a('.45')*y*(F2*B+G2*A)+A*B
    print('signal, low errors, high errors',z,diag,hi)
    need(z>a('.001303') and diag<a('.000126') and hi<a('.000245'))
    ks=x*x*G1*G1+y*y*G2*G2+a('.126')**2*J/13+21600**2*a('3.82e-12')
    need(ks<a('.0066'))
    jump=107*21600*a('1.11e-10')
    need(jump<a('.000257'))
    total=a(0)
    for P in [1,2,4,8]:
        # Estimated squared norm at the next circumference.
        J2=a('.00161')*a('.041')**2*P*exp(-2*a('.65')*a('2.99')*(P-1))
        J2+=(a('.18')*P+1000/a(9))*(214*exp(a('.65')*a('5.34')*(2*P-1)))**2*2*exp(-26*2*P)
        v=(a('.18')*P+a('10.54')/9)*a('.0066')+a('.00496')*a('.126')**2
        total+=(J2*v).sqrt()
        print('left shell projection step',P,(J2*v).sqrt())
    need(total<a('.000192'))
    need(2*16*exp(-a('1.9')*15)<a('1e-9'))
    small=107*21600*exp(a('.65')*a('5.34'))*a('2.2e-23')
    small+=2*107*21600*exp(-23*4)
    need(small<a('1e-12'))
    lower=z-diag-hi-jump-total-a('2e-9')
    print('limit incl. f(A) >',lower,'first-shell coefficient >',lower/a('1.014'))
    need(a('.001303')-a('.000126')-a('.000245')-a('.000257')-a('.000192')-a('2e-9')>a('.00046')*a('1.014'))
    print('All scalar comparisons passed.')


if __name__=='__main__':
    pressure()
    thermal()
    first_gap()
    filters()
    result()
