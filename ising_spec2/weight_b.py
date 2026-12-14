"""A certified lower bound for the magnetic weight at the golden mass."""
from two_bands import read,dec,G,hmax,arb,arb_mat,check,ww,ctx,Q
def verify():
    ctx.prec=768
    C,D,H=read()
    r=dec('-.01542786')
    K=D-2*r*C+r*r*G
    J=C-r*G
    check(ww[0]==() and G[0,0]==1)
    T=arb_mat([[1]]+[[0]]*(len(ww)-1))
    def p(u,M,v):return (u.transpose()*arb_mat(M)*v)[0,0]
    L=arb_mat(K+G/Q(10**13)).inv()
    v=L*arb_mat(G)*T
    v=v/p(v,G,v).sqrt()
    w=L*arb_mat(J)*T
    b=p(v,G,T)-p(v,J,w)
    y=T-v*b
    e=(p(y,G,y)+p(w,K,w)-2*p(y,J,w)).sqrt()
    d=p(v,K,v).sqrt()
    m=(p(v,H,v)*arb(hmax)).sqrt()
    wnorm=p(w,G,w).sqrt()
    print('coefficient, e, w, spread, mass upper',*[x.str(12) for x in [b,e,wnorm,d,m]])
    a=arb
    check(b>a('.19612') and e<a('.000167') and wnorm<159 and d<a('.000004') and m<a('8.638'))
    u=(1+a(5).sqrt())/2
    check(a('5.32729')*u>a('8.6197') and a('5.33617')*u<a('8.6342'))
    check(a('.72478146')-a('.00000148')-a(r)>a('.74'))
    check((a('.000004')/a('.74'))**2<a('1e-10'))
    t=a('9.11')**2
    q=(t-a('8.638')**2-a('1e-10')*t)/(t-a('8.6197')**2)
    check(q>a('.9636'))
    pB=a('.19612')*a('.9636').sqrt()-a('.000167')-159*a('.0000008')
    nu=pB**2*a('8.6197')**3*8/(675*81)
    print('q, projection, magnetic lower',q.str(10),pB.str(10),nu.str(10))
    check(pB>a('.192') and nu>a('.00346'))
if __name__=='__main__':verify()

