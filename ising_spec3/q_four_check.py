"""Finite checks for the charge-curve construction; no spectral or scattering assumptions tested."""
from split_check import mass, w, orders

def check():
    if not __debug__:
        raise RuntimeError("run without -O")
    q=w.arb
    A,B,C,D,F,G,H,J=mass.values()
    def c(i,j):return w.val(w.r(i,j))
    t=q("2.436")
    b=q("7.19")
    d=q("6.22")
    assert D<t and t<F and d<q("6.46")
    assert d<3*t and d<2*t+B and d-1<q("5.48") and d-t<q("3.7841")
    assert 6220-1000==5220 and 6220-2436==3784
    assert b-A+q(".0001")<q("6.191")<q("6.20")<q("6.21")<d
    assert D+J<b and b-2*t<D and b-1-B<2*t and b<3*t
    assert b-t<q("4.755")<q("4.96")
    assert 2*t+C<b and 2*t+2<b
    for i in range(1,5):
        assert all(abs(c(i,j))>0 for j in orders)
        assert i==1 or abs(c(i,29))>1
        if i>1:assert abs(c(i,7)**2-1)>q(".1")
    x=c(4,7)*c(8,7)
    y=c(4,11)*c(8,11)
    lead=x**11-y**7
    assert lead < -q(".0008") and abs(x)>q(".3")
    print("7.19 threshold, ordinary and extra slots, curves A,B,C,AA PASS")
    print("Leading coefficient for DJ against AA:",lead.str(18))
    print("Analytic charge flow, regularity, reconstruction and physical identification are not certified.")

if __name__=="__main__":
    check()
