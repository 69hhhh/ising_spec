"""Arb bounds for the quadratic estimate and extension off the checked grid."""
from flint import arb as a,ctx
from certificate import check
ctx.prec=192
def verify():
    p=a('1.55')
    g=9*p**(a(15)/8)
    tau,beta,xi=a('.145'),a('.061'),a('1.18')
    check(g>a('20.46') and tau*g>a('.5'))
    c,d=a('.121'),a('.119')
    x=(tau-c)*(31*a('.93')-a('13.54'))-beta
    y=(tau-d)*(31*a('.93')-a('18.68'))-beta
    check(x>0 and x*y>((31*a('.07')+a('31.683'))/g-xi)**2/4)
    check((tau-c)*(tau-d)*a('.93')**2>(a('.07')/(2*g))**2)
    for r,K,N,k,m in [('.076','.215','.107','.22','.11'),('.237','.397','.190','.419','.20')]:
        f=1/(1-a(r)/a('5.14'))
        check(a(K)*f<a(k) and a(N)*f<a(m))
    V=a('3.04')
    cross=a('.11')*a('.2')*V+a('.31')*a(12).sqrt()/g
    x=c-tau*a('.22')-beta*a('.11')**2
    y=d-tau*a('.419')-beta*a('.2')**2
    gap=(x+y-((x-y)**2+cross**2).sqrt())/2
    print('cross and gap',cross.str(10),gap.str(10))
    check(gap>a('.009'))
    # Rounding allowances at mesh nodes are included here.
    ro=a('.34')
    k=a('.003')
    E=a('.000007')
    check(1/a('3.05')<ro)
    b=a('.495')
    v=a('.025')
    dg=k*ro**2+E
    dy=k*ro*v+E*b
    check(dg<a('.00036') and dy<a('.000030'))
    check(a('.0247')+dy+a('1e-7')<v)
    # h changes by <5e-6 and the two isolated directions by <1e-6.
    lin=a('.35001')
    t=lin+2*beta*v+V*v+b/g
    cost=2*((t+tau*b)*dy+v*a('5e-6')+b*(tau+1/g)*a('1e-6'))+v**2*a('5e-7')+a('1e-6')
    grad=(t+2*tau*b)*dg+(ro*(V+2*beta)+1/g+2*tau)*dy
    grad+=ro*(a('5e-6')+v*a('5e-7'))+(tau+1/g)*a('1e-6')+a('1e-6')
    print('cost, per-column gradient change',cost.str(10),grad.str(10))
    check(cost<a('.00005') and grad<a('.00027'))
    check(a('.000071')+a(2).sqrt()*a('.00027')<a('.00046'))
    loss=a('.00932')+a('.00005')+12*a('.00046')**2/(4*a('.009'))
    check(loss<a('.00945'))
    target=p**(a(1)/8)*a('.114')
    print('loss and normalized bound',loss.str(10),((a('.1301')-loss)/p**(a(1)/8)).str(10))
    check(target<2*beta and a('.1301')-a('.00945')>target)
if __name__=='__main__':verify()


