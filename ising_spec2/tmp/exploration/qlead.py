from aac_fibers import *
J0=[7,11,13,17,19,23,29]
l=[2,1]
for i in range(2,30):l.append(sp.expand(l[-1]-x*l[-2]))
F=[l[j]-d(j)*l[j].subs(x,y) for j in J0]
G=[norm(sp.resultant(F[0],H,y)) for H in F[1:3]]
q=gcdX(G)
print(q,sp.factor(q.as_expr(),extension=sp.sqrt(5)))
print([d(j) for j in J0])
for i in range(3):
 print(i,sp.degree(F[i],y))
print('opp test',norm(d(11)**3-d(7)*d(13)**2))


for x0 in [1,2-b,(3-b)/5]:
 polys=[sp.Poly(f.subs(x,x0).subs(b,(1+sp.sqrt(5))/2),y,extension=sp.sqrt(5)) for f in F]
 g=reduce(sp.gcd,polys)
 print('x',x0,'Y',sp.factor(g.as_expr(),extension=sp.sqrt(5)))
 def w(j):return (j-1)*l[j-1] # unused
 def grad(j):
    R=l[j]; S=R.subs(x,y)
    return [R.diff(x),-d(j)*S.diff(y),d(j)*(j*S-2*y*S.diff(y))]
 D=norm(sp.Matrix([grad(j) for j in J0[:3]]).det().subs(x,x0))
 D=sp.Poly(D.subs(b,(1+sp.sqrt(5))/2),y,extension=sp.sqrt(5))
 print('gcd D',g.gcd(D))

