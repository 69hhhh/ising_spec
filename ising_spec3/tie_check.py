"""Arb checks for the one-handed threshold separator and the causal lens."""
from phase_real_check import mass, w, J, sigs, a

def verify():
    if not __debug__: raise RuntimeError("use assertions")
    z=J-2
    assert sigs[7]-2 < -2 and abs(sigs[11]-2)<29
    for row in [(7,),(4,6),(2,5),(8,)]:
        y=sum(mass[i] for i in row)
        c=(y*y+z*z-1)/(2*y*z)
        r=1/(c+(c*c-1).sqrt())
        aa=y-z*r
        v=sum(w.val(w.r(i,7)) for i in row)
        x=(v-aa**7)/r**7
        t=r**7*(v-aa**-7)
        assert aa>1 and r>0 and r<1 and x < -9 and abs(t)<a(".1")
        print(row, "xi7", x.str(10), t.str(10))
    assert 1+J< a("6.32")
    print("PASS. For the conjugate pair use the interval test in one_mass_check.py.")
if __name__=="__main__": verify()
