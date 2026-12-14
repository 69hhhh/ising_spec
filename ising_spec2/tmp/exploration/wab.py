"""A certified lower bound for the magnetic weight at the golden mass."""
from two_bands import read,dec,G,hmax,arb,arb_mat,check,ww,ctx,Q
def verify(r):
    ctx.prec=768
    C,D,H=read()
    r=dec(r)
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

verify('.72478146')
verify('-.01542786')
