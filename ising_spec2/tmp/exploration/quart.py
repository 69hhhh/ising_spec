import sympy as s
u,v,w=s.symbols('u v w')
A=(1,2,3,-6)
P=[4,0,-2*u,3*v]
for i in range(4,30):
 P.append(s.expand(-u*P[-2]+v*P[-3]-w*P[-4]))
goal=lambda n:sum(k**n for k in A)
ds=[7,11,13,17,19,23,29]
f=lambda n:s.cancel((P[n]-goal(n)).subs(w,u**2-s.Rational(goal(7),7)/v)).as_numer_denom()[0]
print(P[7],f(11),f(13))
r=[s.resultant(f(11),f(j),u) for j in [13,17,19]]
d=s.gcd(s.gcd(r[0],r[1]),r[2])
print(s.factor(d))
V=s.Rational(goal(3),3)
print(V,s.gcd(f(11).subs(v,V),f(13).subs(v,V)))
print(s.Matrix([[1]+list([i**(j-1) for j in [7,11,13]]) for i in A]).det())

