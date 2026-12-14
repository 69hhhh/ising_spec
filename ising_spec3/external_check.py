"""Arb inequalities for Euclidean time shifts with a J wave packet (§§105–107)."""
from split_check import w,mass
a=w.arb
def check():
    D,J=mass[4],mass[8]
    k=D*(a.pi()/30).sin()
    c,l,d,h=a("2.618"),a("3.40"),a("2.98"),a("5.235")
    assert J<a("4.80") and a("5.83")<D+a("3.436")
    assert a("1.80")<a("5.83")-a("4.80")+l-c
    assert a("3.60")<a("6.32")-a("4.80")+l
    rate=c-l/2-a(".557")*(a("4.81")-l+a(".90")-2*(a(".45")**2-a(".252")**2).sqrt())
    print("short-time lower bound",rate.str(12))
    assert rate>a(".045")
    assert 2*D<a("4.81") and k<a(".252")
    assert J*c>2*D*D
    v=c-h/2
    slope=a("1.001")*k/(c-J/2)
    b=a("1.001")*k/(c-a("4.72")/2)
    assert slope<a("1.112") and b<a(".98")
    print("slope bounds",slope.str(12),b.str(12))
    high=slope*v-a(".001")*k
    assert a("1.001")*v/(c-a("4.72")/2)>a(".001")
    assert high<a(".00033")<v
    assert a(".001")*k<v and l/2>mass[2]-1
    g=d-c-(a("1.112")**2-1)*(c-l/2)
    assert g>a(".14")
    for u in (l/2,h/2):
        assert u*u+(a("1.112")*(c-u))**2<c*c
    assert a("5.10")/2<c
    print("high-energy K bound",high.str(12),"gap coefficient",g.str(12))
    print("External J time cuts PASS. Analytic continuation and spectral limits are not tested.")
if __name__=="__main__":
    check()
