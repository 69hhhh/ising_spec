"""Strict margins for the two annular tests. All comparisons use Arb."""
from flint import arb as A,ctx
ctx.prec=192
def check(ok):
    if not ok:raise ArithmeticError('margin failed')
def rng(a,b):
    return A(a).union(A(b))
theta=A.pi()/30
u=(1+A(5).sqrt())/2
r3=2*theta.cos()
r4=2*u*(7*theta).cos()
r5=2*u*(4*theta).cos()
r6=u*r3
r7=u*r4
check(1<u<r3<2<r4<r5<r6<r7)
check(A('3.21')<r6<A('3.23') and r4<A('2.405'))
b,c=A('1.999'),A('2.618')
check(c<1+u)
p=rng('-.001','.001')
def margin(y,m,H):
    E=(m*m+1-y*y)/(2*m)
    F=(m*m+y*y-1)/(2*m)
    k=(1-E*E).sqrt()
    d=(b-c)/2
    g=(b+c-H)/2
    v=(m*m+p*p).sqrt()/m
    return g-((v*(E-F)/2-d)**2+(v*k)**2).sqrt()
def bins(a,b):
    return [rng(A(i)/100000,A(i+1)/100000) for i in range(a,b)]
h=A('3.230001')
check((A('3.23')**2+p*p).sqrt()<h)
l=min(margin(r4,m,h).lower() for m in bins(321000,323000))
print('A+D, window, min margin',l.str(10))
check(l>A('.021'))
check((u*u+p*p).sqrt()<u+A('.000001'))
check(A('9.11')/A('5.33617')>A('1.70') and A('13.94')/A('5.32729')<A('2.617'))
l=min(margin(y,u,u+A('.000001')).lower() for y in bins(170000,261700))
print('A+M to B, min margin',l.str(10))
check(l>A('.00012'))
check(r6-r4<1 and r7-r6<1)
print('masses 3,4,6',r3.str(12),r4.str(12),r6.str(12))
for y,m in [(r3,r5),(u,r4),(r4,r6)]:
    E=(m*m+1-y*y)/(2*m)
    F=m-E
    B=F+(1-E*E)/(2-E)
    print('A+y -> m, necessary second gap when b1=2',y.str(8),m.str(8),B.str(12))
    if y is r3:check(B>A('2.0204'))
    if y is r4:check(B<A('2.573'))

