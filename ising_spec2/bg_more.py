"""Arb checks for the enlarged first gap in the BG argument."""
from flint import ctx, arb
from af_known import check
ctx.prec=150
g=arb.pi()/30
B=2*(6*g).cos()
C=2*g.cos()
G=B*C
d=B+G
P=(B-(4*g).cos())/(5*g).cos()
j=arb("4.418")
I=arb("2.989")
def lower(i,j,x,h):
    L=(i+G-j)/2
    v=1/arb(x).cosh()
    return i*(j-G)-B*B-2*B*L*(h*g).cos()*v+j*L*L/(G-L)*(1-v*v)
if __name__=="__main__":
    l=(2*B+G-j)/2
    check(arb("1.019")>l>1)
    check((2+G-j)/2<arb(".401"))
    check(2*(j-G)>arb("2.399"))
    check(1+C>I and 2*B<1+arb("12.905")/arb("5.33617"))
    check(2*B<1+B+1 and 2*B<B+C and 2*B<4)
    check(B-1<P<1 and B<C<2)
    for m,h,k in [(B-1,0,0),(P,4,5),(arb(1),6,6),(B,12,6),(C,16,5)]:
        if 0<h<10:
            check(m*((h+k)*g).sin()>arb("1.019")*((10-h)*g).sin())
        a=m*((10-k)*g).cos()-1
        check(1+m*m-2*m*((10-k)*g).cos()<arb("2.399"))
        check(m*m-1-2*a+arb(".802")*a<arb("2.399"))
        check(abs(1-m)**2+arb(".802")*abs(1-m)<arb("2.399"))
    check(C*(6*g).cos()>1)
    for i,x,h in [(2*B,".89",0),(2*B,".74",6),(2*B,".60",8),(2*B,".38",10),(I,".50",10),(I,".33",11)]:
        a=lower(i,j,x,h)
        print(i,x,h,a)
        check(a>0)
    print("PASS")

