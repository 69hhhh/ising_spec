import sympy as s
x,y,t,v,M=s.symbols('x y t v M')
Z=2
mod=61
L=lambda j:pow(Z,j,mod)
B=(L(6)+L(-6))%mod
m=B*(L(14)+L(-14))%mod
p=[3,M,M*M-2*M*v];l=[2,M*pow(B,-1,mod)]
for j in range(3,30):p.append(s.expand(M*p[-1]-M*v*p[-2]+v*p[-3]))
for j in range(2,30):l.append(s.expand(M*l[-1]*pow(B,-1,mod)-l[-2]))
T=pow(L(-2),1,mod)
print(B,m,T)
def q(j,sign):
    u=(1+sign*T)%mod
    uinv=pow(u,-1,mod)
    a=uinv*pow((1+sign*L(2))%mod,-1,mod)%mod
    b=sign*L(2)*pow((1+sign*L(2))%mod,-1,mod)%mod
    return pow(u,j,mod)*sum((-a)**k*s.binomial(j-k,k)*j//(j-k)*b**2*k*(k+1)//2 for k in range(j//2+1))%mod
J=[]
for j in [7,11,13,17,19,23,29]:
    c=(L(6*j)+L(-6*j))%mod
    Jj=(q(j,1)+q(j,-1))%mod
    f=p[j]-c*l[j]
    J.append([int(s.diff(f,k).subs({M:m,v:-1}))%mod for k in [M,v]] + [int(Jj)*c*pow(B*(1-L(2))*pow(m,-1,mod),j,mod)%mod])
    print(j,Jj,J[-1],s.Matrix(J[:3]).det()%61 if len(J)>=3 else '')

