"""Arb verification of the reversed BG three-point Cauchy domains."""
from flint import arb, acb, ctx
from af_known import check
ctx.prec=128
r=arb.pi()/30
B=2*(6*r).cos()
G=2*B*r.cos()
g=1+2*B*(7*r).cos()
j=arb("3.418")
boxes=[(890,40),(830,67),(740,100),(650,130),(590,150),(510,175),
       (410,200),(320,220),(200,240),(100,250)]
def bounds(x,h):
    w=acb(x,h*r)
    m=(B*B+G*G+2*B*G*w.cosh()).sqrt()
    e=(m+(B*B-G*G)/m)/2
    f=(m-(B*B-G*G)/m)/2
    k=(B*G*w.sinh()/m).imag
    return e.real,f.real,k,m.real
def box(x0,x1,h0,h1,depth=0):
    check(depth<37)
    x=arb(x0+x1,x1-x0)/2000000
    h=arb(h0+h1,h1-h0)/2000000
    a,c,k,m=bounds(x,h)
    if a<2 and c<g and m>j and (2-a)*(g-c)-k*k>arb(".0002"):
        return 1,depth
    if (x1-x0)*3>h1-h0:
        u=(x0+x1)//2
        aa=box(x0,u,h0,h1,depth+1)
        bb=box(u,x1,h0,h1,depth+1)
    else:
        u=(h0+h1)//2
        aa=box(x0,x1,h0,u,depth+1)
        bb=box(x0,x1,u,h1,depth+1)
    return 1+aa[0]+bb[0],max(aa[1],bb[1])
if __name__=="__main__":
    check(G<2*B<g<j)
    check(1+arb("12.905")/arb("5.33617")>j)
    check(B>g-2 and B+G-2<G)
    a,c,k,m=bounds(arb(".89"),arb(0))
    check(a<arb("1.903") and c<arb("3.371"))
    for x,h in boxes:
        print(x,h,*box(0,x*1000,0,h*10000))
    print("PASS")

