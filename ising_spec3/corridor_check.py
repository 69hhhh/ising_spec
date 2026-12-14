"""Arb estimates of section 58 and exact charge derivatives in sections 59 and 61."""
from split_check import mass
from higher_cut import w
from endpoint_check import gaps
import sympy as sp

a = w.arb
A,B,C,D,F,G,H,J=mass.values()

def angle_checks():
    gamma=a.pi()/30
    assert gamma**2/2<a('.0055')
    assert 1-(4*gamma).cos()>a('.086') and (4*gamma)**2/2<a('.0878')
    assert 1-(2*gamma).cos()>a('.0218') and (2*gamma)**2/2<a('.022')
    assert 4*gamma<a('.42') and 2*gamma<a('.21')
    assert a('2.436')+3>max(B,C)+a('3.42')
    assert D>a('2.404') and F>a('2.95') and C>a('1.989')
    for i,k,h,code in [(1,5,H,7),(4,4,J,8)]:
        mu=mass[i]+mass[k]
        for l in range(1,5 if code==7 else 4):
            m=mass[l]
            g=gaps[l]
            L=m+a('3.42')
            assert L>max(m,h-m,mu-m) and 4*g*L>h**2
            assert g-m>a('.0109')
            print('channel',l,code,'L',L.str(11),'L+m-mu',(L+m-mu).str(8),
                  '4gL-M^2',(4*g*L-h**2).str(8))
    for mu,k,t,G0 in [(A+F,'.27','.007','.00204'),(2*D,'.695','.15','.01254')]:
        k=a(k)
        assert (mu-a('3.42'))/2<k
        assert a('.0055')*(k.sqrt()/(1-k.sqrt()))**2<a(t)
        assert k*a('.0055')/(1-k)<a(G0)
    # Use concavity of sin on the angle interval. Bound every displayed decimal outwards.
    assert a('.27')*(3*gamma)**2/2/a('.73')<a('.0184')
    assert 1-a('.27')/F>a('.908') and 1+C-F>a('.0325')
    assert 2*a('.00204')/a('.0325')<a('.126')
    assert a('.00204')*2/a('.908')<a('.0046')
    assert 10-((a('.0878')*5).sqrt()+a('.00204').sqrt())**2>2
    assert ((a('.0878')*5).sqrt()+a('.00204').sqrt())**2<a('.51')
    assert a('.00204')/(a('.908')*F)<a('.001')
    assert (a('.0055').sqrt()+a('.007').sqrt())**2<a('.03')
    assert a('.0109')*(a('1.97')-a('.51'))/2>a('.00204')
    assert 1-a('.695')/D>a('.71') and a('.01254')/a('.71')<a('.0177')
    assert a('2.618')-D>a('.213') and 2*a('.01254')/a('.213')<a('.118')
    assert a('.0177')*2/D<a('.0148')
    assert (a('.0055').sqrt()+a('.15').sqrt())**2<a('.22')
    assert (a('.022').sqrt()+(a('.0177')/(12*D)).sqrt())**2<a('.10')
    assert a('1.9')*12-a('.118')>22
    assert ((12*a('.022')).sqrt()+(a('.0177')/D).sqrt())**2<a('.37')
    assert (a('1.78')-a('.37'))*(2-B)/2>a('.26')
    assert a('.695')*a('.0055')/(1-a('.695')/a('1.989'))<a('.00589')
    assert (a('1.78')-a('.37'))*a('.0109')/2>a('.00589')
    for lin,fac,sq,r,bound in [('.086','.42','.0046',5,'.36'),('.0218','.21','.0148',23,'.37')]:
        assert a(lin)*r-a(fac)*(a(sq)*r).sqrt()>a(bound)
    assert w.val(w.r(1,11))>0 and w.val(w.r(2,11))>0 and w.val(w.r(7,11))<0

def higher_checks():
    gamma=a.pi()/30
    assert 2*a('2.436')+B>a('6.32') and H+a('2.436')>a('6.32')
    assert a('3.436')+F>a('6.32')
    assert D+a('3.42')-a('2.436')<a('3.39')
    assert F+a('.01')<1+C and 2*F+a('.01')-a('2.436')<a('3.487')
    for i in [4,5,6]:
        g=gaps[i] if i!=6 else 2*B
        m=mass[i]
        L=D+a('3.42') if i==4 else a('6.32')
        assert g-m>a('.017')
        for mu,M,t in [(A+F,H,'.43'),(2*D,J,'.86')]:
            assert (m+mu-L)/2<a(t)
            assert L>max(m,M-m,mu-m) and 4*g*L>M**2
    for i in (7,8):
        r={k:w.val(w.r(i,k))/mass[i]**k for k in (7,11,13)}
        assert abs(r[11]**3-r[7]*r[13]**2)>0
    for k,goal,td,coeff,m in [('.43','.00278','.007','.854',F),('.86','.00669','.03','.642',D)]:
        k=a(k)
        assert 1-k/m>a(coeff)
        assert k*a('.0055')/(1-k/a('2.95'))<a(goal)
        assert k*a('.0055')/(1-(k/a('2.95')).sqrt())**2<a(td)
    assert a('.43')*(3*gamma)**2/2/(1-a('.43')/a('2.95'))<a('.025')
    assert 2*a('.00278')/a('.0325')+a('.05')<a('.222')
    assert 2*a('.00278')/a('.854')<a('.0066')
    assert 5*a('.086')-a('.42')*(5*a('.0066')).sqrt()>a('.35')
    assert ((5*a('.0878')).sqrt()+a('.00278').sqrt())**2<a('.52')
    assert a('.017')*(a('1.97')-a('.52'))/2>a('.00278')
    assert a('.00669')/a('.642')<a('.0177')
    assert a('.017')*(a('1.78')-a('.37'))/2>a('.00669')
    print('Higher spectator bounds and rank comparisons PASS.')

def jet_checks():
    x,R,q,c,n,b,h,f,e=sp.symbols('x R q c n b h f e')
    for eps in [1,-1]:
        dz=eps*n**2/x/(b**2/c**2-n**2/x**2)
        z=eps*x+dz*h
        T=c+eps*x
        residual=n**2/z+b**2/(T-z)-b**2/c-eps*n**2*(1+h)/x
        charge=eps*(e*z**7+f*(T-z)**7-f*c**7)
        assert sp.cancel(residual.diff(h).subs(h,0))==0
        assert sp.cancel(charge.diff(h).subs(h,0)-7*(e*x**6-f*c**6)*dz/eps)==0
    for j in [7,11]:
        a1=x/(x*x-1)
        second=0
        for eps in [1,-1]:
            a2=-(eps/x**3+1/R)*a1**2/(1-1/x**2)
            z=eps*x+eps*a1*h+a2*h*h
            y=R+eps*x-z
            res=1/z+R*R/y-R-eps*(1+h)/x
            assert all(sp.cancel(res.diff(h,k).subs(h,0))==0 for k in range(3))
            second+=(z**j+q*(y/R)**j).diff(h,2).subs(h,0)/2
        predicted=2*a1*a1*(-j*(x**(j-1)-q/R)/(R*(1-1/x**2))+j*(j-1)*q/(2*R**2))
        assert sp.cancel(second-predicted)==0
    print('Charge jets at orders 7 and 11 PASS.')

if __name__=='__main__':
    angle_checks()
    higher_checks()
    jet_checks()
    print('PASS. Finite estimates only. No test of analytic continuation or spectral reconstruction.')

