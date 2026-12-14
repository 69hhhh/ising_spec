"""Certified inequalities for the distinct real sign patterns in §§103–104."""
from split_check import w,mass

def check():
    a=w.arb
    J=mass[8]
    def xi(i,j):
        return w.val(w.r(i,j))
    assert a("4.7833")<J<a("4.784")
    assert J**2/a("2.809")-a("2.809")>a("5.3")
    assert J/a("2.436")<2 and J-a("2.809")>a("1.97")
    assert a("2.809")-1<a("1.81")<mass[3]
    assert a("4.809")<2*mass[4]
    assert a(".74")<-xi(8,7)<a(".75")
    assert xi(8,11)<0 and xi(8,13)>0 and xi(8,17)>0
    assert xi(7,13)<0 and xi(4,17)+xi(6,17)<0 and xi(2,13)+xi(5,13)<0
    eps=a(".05")
    assert 2/(eps**3*eps.sqrt())+128<a("5.3")**7
    assert 2*eps**2*eps.sqrt()/a("1.97")<a(".74")/128/a("4.784")
    print("Signed real AAZ inequalities PASS. No assumption on model eigenvalues tested.")
if __name__=="__main__":
    check()
