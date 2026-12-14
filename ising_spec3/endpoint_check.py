"""Finite inequalities at the antiparallel configuration. No analytic or spectrum test."""
from split_check import mass
from higher_cut import w
from itertools import product

a=w.arb
A,B,C,D,F,G,H,J=mass.values()
gaps={1:2,2:2,3:2,4:a('2.618'),5:1+C}
def geometry():
    assert a('.0109')*(a('1.934')-a('.46'))>a('.066')*a('.09')
    gamma=a.pi()/30
    for i,k,u,v,h,bound,code in [(1,5,3,1,H,'.066',7),(4,4,1,1,J,'.027',8)]:
        mi,mk=mass[i],mass[k]
        loss=mi+mk-h
        assert 0<loss<a(bound)
        pair=mi*mk/(mi+mk)*(1-((u+v)*gamma).cos())
        disp=loss/min(gaps[i]-mi,gaps[k]-mk)
        assert 1+disp<a('3.1') and loss/pair+disp<a('3.1')
        cols=[((a('3.1')*(1-(t*gamma).cos())).sqrt()+(a('.066')/m).sqrt())**2
              for t,m in [(u,mi),(v,mk)]]
        assert max(cols)<a('.46') and min(cols)<a('.09')
        print(code,'loss',loss.str(10),'bounds',disp.str(10),(loss/pair+disp).str(10),
              'negative columns',*(c.str(10) for c in cols))
        for j in range(1,5 if code==7 else 4):
            assert gaps[j]-mass[j]>a('.0109')
            if code==8 and j<3:assert mass[j]+loss<2
            for l,n in product((i,k,j),(1,7,11,13,17,19)):
                assert abs(w.val(w.r(l,n)))>0
            print('Channel',j,code,'upper',(mass[j]+mi+mk).str(10))
    assert 1+F-H < A+B-D
    assert 2*D-J<a('.027')
    assert H-1<F and H-1>a('2.48')
    print('PASS. Static coincidences, moving packet estimates and analytic inputs are not tested.')

if __name__=='__main__':geometry()

