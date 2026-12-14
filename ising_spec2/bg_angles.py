"""Exact pair incidences, exclusion of a parallel component and strict real inequalities."""
from bb_g import s,v,L,l,p,c
from ward_pairs import check, r, z, mod, C, val, conj, auto, chi
def norm(x):return (x*conj(x))%mod
def fold(x):return min(x%60,(-x)%60)
def match(x,y):
    check((x-y)%mod==0)
    for j in chi:check(auto((x-y)%mod,j)%mod==0)
def residue_test():
    m=l(1,0)
    out=[]
    for Y in (lambda j:1,c,lambda j:(L(j)+L(-j))%p):
        a=m*v*v-(m*m+1-Y(1)**2)*v+m
        b=Y(1)**7*(v**7-l(7,0))+Y(7)*(m-v)**7
        out.append(int(s.resultant(a,b,v))%p)
    print('BB parallel vs AA AB AC',out)
    check(out==[19,35,52])
A,B,K,D,F,G,H,J=[r(j) for j in range(1,9)]
aa={2,12,20}
ab={8,14,18,24}
bb={2,8,12,14,18,20,24}
def crossings(t,allowed):
    d={}
    for h in range(30):
        k,m=fold(h-t),fold(h+t)
        if k in allowed or m in allowed:
            d[h]=(k if k in allowed else 0,m if m in allowed else 0)
    return d
def main():
    residue_test()
    for i in (24,26,30):check(val(norm(z(i)+B-A))<1)
    check(val(G-D)<1 and val(H-G)<1)
    for i in (8,14,18):check(sum(fold(i+j) in aa for j in (-6,6))==1)
    t=crossings(6,ab)
    check(t=={2:(0,8),8:(0,14),12:(0,18),14:(8,0),18:(0,24),20:(14,0),24:(18,0)})
    print('BB',t)
    t=crossings(1,bb)
    print('BG',t)
    check(t=={1:(0,2),3:(2,0),7:(0,8),9:(8,0),11:(0,12),13:(12,14),
              15:(14,0),17:(0,18),19:(18,20),21:(20,0),23:(0,24),25:(24,0)})
    match(B*C(1),G)
    match(G*z(-1)+B*z(2),J)
    match(G+B*z(29),B*z(1))
    match(G+B*z(25),K*z(4))
    match(norm(B*z(13)+G),norm(H))
    match(norm(B*z(19)+G),norm(F))
    for i in range(30):
        check(norm(B*z(i)+G)!=0)
        check(norm(B*z(i)+B*z(1))!=0)
        check(bool(norm(B*z(i)+B*z(-1)))==(i!=29))
        check(norm(B*z(i)+B)!=0)
        for t in (6,-6):check(norm(B*z(i)+z(t))!=0)
    check(val(norm(B*z(29)+G-B))<val(norm(2*A-B)))
    lam=(2*A+B-G)/2
    check(0<val(G-2*B+lam)<val(lam))
    check(val(B)<2 and val(G)<2*val(B) and 3*val(B)<5)
    print("PASS")
if __name__=='__main__':main()

