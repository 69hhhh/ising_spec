from ward_pairs import *
def three(i,h):
    # normalize total +/- = h. extra B component v. A1+A2=h-v, product=(h-v)*v/(h*v-i²)
    H=r(h);M=r(i)
    s=[H,P([-1])];d=[-M*M%mod,H];y=[P([]),P([1])]
    n=[[P([2])],s]
    for j in range(2,30):
        n.append(sub(mul(n[-1],mul(s,d)) if j>2 else mul(n[-1],s),
                     mul(n[-2],mul(s,y)) if j<=2 else mul(n[-2],mul(s,mul(d,y))) if j==3 else mul(n[-2],mul(s,mul(d,y)))))
    def row(j):
        # actually p_j*d^floor(j/2)
        p0=[P([2])];p1=s;D=[P([1])]
        for l in range(2,j+1):
            p0,p1=p1,sub(mul(p1,mul(s,d) if l%2==0 else s),mul(p0,mul(s,y)))
            if l%2==0:D=mul(D,d)
        return sub(p1,mul(D,[r(h,j)]+[P([])]*(j-1)+[-r(i,j)*inv(M**j%mod)%mod]))
    a=gcd(row(7),row(11))
    print(i,h,'deg',len(a)-1)
    if len(a)>1:print(a)
for i in (1,2):three(i,7)
