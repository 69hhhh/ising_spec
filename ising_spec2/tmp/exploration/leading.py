import sympy as s
x,y,t,b=s.symbols("x y t b")
def rem(q):
 return s.rem(q,b*b-b-1,b)
p=[3,t,t*t-2*x]
for j in range(3,30):p.append(s.expand(t*p[-1]-x*p[-2]+y*p[-3]))
# normalize B to 1, q_j = sigma_j(B)/B^j
def u(j):return rem((b if j%10 in (1,9) else 1-b)*(b-1)**j)
J=(7,11,13,17,19,23,29)
R=[p[j].subs(t,1)-u(j) for j in J]
if __name__=='__main__':
 print("7",s.factor(R[0]))
 d=R[0]
 H=None
 for a in R[1:4]:
    T=rem(s.resultant(d,a,y))
    H=s.gcd(H,s.Poly(T.subs(b,(1+s.sqrt(5))/2),x,extension=s.sqrt(5))) if H else s.Poly(T.subs(b,(1+s.sqrt(5))/2),x,extension=s.sqrt(5))
    print(H.degree(),s.factor(H.as_expr(),extension=s.sqrt(5)),flush=True)
 print("aab",s.factor(s.gcd(s.Poly(R[0].subs({b:(1+s.sqrt(5))/2,y:0}),x,extension=s.sqrt(5)),s.Poly(R[1].subs({b:(1+s.sqrt(5))/2,y:0}),x,extension=s.sqrt(5))).as_expr()))

