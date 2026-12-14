from adb_fibers import *
def test(i):
    def tbl(i,v):
        return {j:sub(L(j),[(coeff(i,j)*v**j+coeff(6,j)*(E-v)**j)%mod]) for j in (7,11,13)}
    rows=[tbl(i,k*E) for k in range(82)]
    vals=[]
    for j in [11,13]:
        n=3*j+(j//2)*7
        T=interpolate([Syl(h,j) for h in rows[:n+1]])
        print(len(T)-1)
        vals.append(T)
    def remove_root(v):
        count=0
        while all(not rem(f,[-v,E]) for f in vals):
            for k in range(2):vals[k]=quotient(vals[k],[-v,E])
            count+=1
        return count
    print(i,remove_root(E))
    for w in range(60):
        a=prod(r(i),z(w));v=prod(a,inv(a+G))
        h=remove_root(v)
        if h:
            q=tbl(i,v);g=gcd(gcd(q[7],q[11]),q[13]);print(w,h,len(g)-1,g[0]==O)
    remgcd(*vals)
for i in (1,2):test(i)
