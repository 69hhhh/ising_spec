import sympy as s
T,U,V,W=s.symbols("t u v w")
J=[7,11,13,17,19,23,29]
f=[4,T,T*T-2*U,T**3-3*T*U+3*V]
f.append(s.expand(T*f[-1]-U*f[-2]+V*f[-3]-4*W))
for j in range(5,30):
 f.append(s.expand(T*f[-1]-U*f[-2]+V*f[-3]-W*f[-4]))
def test(p=61,z=2):
    r=lambda j:sum(pow(z,j*k%60,p) for k in [-7,-5,5,7])%p
    g=r(1)
    a={j:s.Poly(f[j].subs(T,g)-r(j),W,V,U,modulus=p) for j in J}
    b,c=a[7].as_expr().coeff(W),a[7].as_expr().subs(W,0)
    r0=s.Poly(s.resultant(b,c,V),U,modulus=p)
    print('g',g,'base',s.factor_list(r0))
    v0=s.Poly(-b.coeff(V),U,modulus=p).invert(s.Poly(U**2,U,modulus=p)).as_expr()*b.subs(V,0)
    print('V',v0)
    print('exc point solving at infinity')
    F={j:s.Poly(s.resultant(a[7].as_expr(),a[j].as_expr(),W),V,U,modulus=p) for j in J[1:]}
    print('degs',[(k,t.degree(V),t.degree(U)) for k,t in F.items()])
    H=[]
    for j in [13,17,19]:
        # sympy finite field 
        u=s.resultant(F[11].as_expr(),F[j].as_expr(),V)
        h=s.Poly(u,U,modulus=p)
        H.append(h)
        print(j,h.degree())
        common=H[0]
        for k in H:common=common.gcd(k)
        if j>13:print(common.factor_list())
if __name__=='__main__':test()



