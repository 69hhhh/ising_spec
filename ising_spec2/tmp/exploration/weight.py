from two_bands import *
C,D,H=read()
r=dec('-.01542786')
K=D-2*r*C+r*r*G;J=C-r*G
print(G[0,0],C[0,0],D[0,0],ww[:6])
T=arb_mat([[1]]+[[0]]*(len(ww)-1))/arb(G[0,0]).sqrt()
def p(u,M,v):return (u.transpose()*arb_mat(M)*v)[0,0]
for n in [7,9,10,11,12,13,14,15,16,18,20]:
 L=arb_mat(K+G/Q(10**n)).inv()
 v=L*arb_mat(G)*T;v=v/p(v,G,v).sqrt()
 w=L*arb_mat(J)*T
 b=p(v,G,T)-p(v,J,w)
 y=T-v*b
 e=p(y,G,y)+p(w,K,w)-2*p(y,J,w)
 print(n,*(float(t) for t in [b,p(v,K,v).sqrt(),(p(v,H,v)*arb(hmax)).sqrt(),p(w,G,w).sqrt(),e.sqrt()]),flush=True)

