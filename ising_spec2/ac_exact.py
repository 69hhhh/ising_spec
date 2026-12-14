"""Exact common-charge obstruction from the AA and AB continua on AC."""
from ad_linear import power, prod, add, sq
from ward_pairs import r, C, P, mod, sub, mul, gcd, check
E=P([1])
X=[P([]),E]

def trace_norm(i,j):
    L,U=power(i,j)
    Y=[E-prod(r(i),r(i)),E]
    return add(add(L,L),mul(Y,U)),add(sq(L),mul(U,add(mul(L,Y),mul(X,U))))

def resultant(i,j):
    t,q=trace_norm(3,j)
    T,Q=trace_norm(i,j)
    a=sub(t,T);b=sub(Q,q)
    return add(sq(b),mul(a,add(mul(b,t),mul(a,q))))

def verify():
    for i in (1,2):
        p=resultant(i,7);q=resultant(i,11)
        # remove listed monic factors first to keep coefficients small
        vals=[(P([]),9-i),(E,4),(prod(r(2),r(2)),4)]
        if i==1:
            vals.append((prod(r(8)-r(5),r(8)-r(5)),4))
        else:
            vals.extend([(prod(r(4),r(4)),4),(2*E,2),
                         ((E+r(3)**2+r(3)*C(11))%mod,2)])
        from ad_linear import quotient
        print('Y',i,'degrees',len(p)-1,len(q)-1)
        for a,b in vals:
            for _ in range(b):
                p=quotient(p,[-a,E]);q=quotient(q,[-a,E])
        check(gcd(p,q)==[E])
        print('gcd degree',sum(b for a,b in vals),'residual degrees',len(p)-1,len(q)-1,'coprime')
if __name__=='__main__':verify()
