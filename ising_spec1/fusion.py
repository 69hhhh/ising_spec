"""Exact resultant and sign tests for mixed couplings, with spins 7,11."""
from mixed_poles import S,R,check,X,Y,a,b,f,g,D,r,rectangle,comb
t=S.Symbol("t")
spins=(7,11,13,17,19,23,29)
def U(s,a,b):
    return sum((-1)**j*comb(s-j-1,j)*a**(s-1-2*j)*b**j for j in range((s+1)//2))
def FG(s):return U(s,a,Y),U(s,b,X*Y)
def bba(s):
    P=S.Poly(2*S.chebyshevt(s,t/2),t)
    return sum(P.nth(j)*X**((s-j)//2) for j in range(1,s+1,2))
def aab(s):
    P=S.Poly(2*S.chebyshevt(s,t/2),t)
    return sum(P.nth(j)*X**((j-1)//2) for j in range(1,s+1,2))
def signs(name,q,c):
    values=rectangle(q,R("1.6083")**2,R("1.6213")**2,R("1.9778")**2,R("1.993")**2)
    check(min(values)>R(c))
    print(name, ">",c,"; minimum coefficient",float(min(values)))
def result():
    check(FG(7)==(f,g) and aab(7)==r(X))
    l=(X-Y)**2-2*X-Y+1
    m=(X-1)**2-X*Y
    P=(X-1)*(X-Y)*l*m
    powers=[]
    for s in (7,11):
        u,v=FG(s)
        p=S.cancel((v-bba(s)*u)/(s*P))
        check(S.denom(p)==1)
        print("quotient",s,"degrees",S.Poly(p,X,Y).degree_list())
        powers.append(p)
    q=X**3-2*X**2*Y-3*X**2+X*Y**2+2*X*Y+3*X-Y**2+Y-1
    check(powers[0]==q)
    print("degree 7 quotient",powers[0])
    quart=X**4-8*X**3+14*X**2-7*X+1
    res=S.resultant(*powers,Y)
    check(S.expand(res-(X-1)**6*(X**2-3*X+1)**2*quart**2)==0)
    print("resultant =",S.factor(res))
    for name,p,c in [('minus l',-l,'6'),('minus m',-m,'7'),('minus quart',-quart,'17')]:
        signs(name,p,c)
    q2=X**3-X**2*Y-3*X**2+X*Y**2-2*X*Y+3*X-Y**2+2*Y-1
    check(S.expand(X**3*f-g*r(X)+7*(X-1)*(Y-1)*((X-1)**2-Y)*D*q2)==0)
    signs("Y-(X-1)^2",Y-(X-1)**2,'1.25')
    signs("minus q2",-q2,'10')
    check(S.rem(bba(7)*r(X)-X**3,X**2-3*X+1,X)==0)
    for s in spins:
        p,q=FG(s)
        check(S.rem(X**((s-1)//2)*p-aab(s)*q,D,Y)==0)
    print("All seven AAB identities hold modulo D.")
if __name__=='__main__':
    result()


