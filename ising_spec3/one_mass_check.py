"""Remaining AAZ endpoint. Interval bounds apply to algebraic solutions, not the model."""
from phase_real_check import sigs, J, a
from collections import Counter
Z=J-2

def diff(j,q):
    # minus-hand coefficient multiplied by (P/Q)^l
    P=J/q-Z
    Q=J*q-Z
    l=j//2
    d=(P/Q)**l
    S=4-J*Z*(q-1)**2/q
    # T_j(S)=(2*cos(j*alpha))/(2*cos(alpha)), S=4 cos^2(alpha).
    b,c=a(1),S-3
    for k in range(3,j,2): b,c=c,(S-2)*c-b
    return sigs[j]*q**j*d-Q*c,d

def verify():
    if not __debug__: raise RuntimeError("run without -O")
    print("Z",Z.str(17),"qmax",(J/Z).str(14))
    # [1,1.01] direct: G7 lower bound at 1-O((q-1)^2), strict slope.
    # Q>=2+4.78x and P<=2, hence Q*(Q/P)^3>2+19x .
    assert J>a("4.78") and J*Z<14
    assert sigs[7]<-a(".74723")
    # T7(4+u) = 1+6u+5u^2+u^3
    assert (a(2)+19*a(".01"))*84*a(".01") < 19
    assert J/Z<a("1.72")
    ct=Counter()
    todo=[(101,172,100)]
    while todo:
        i,j,n=todo.pop()
        q=a(i).union(a(j))/n
        u,d=diff(7,q)
        if abs(u)>(2-sigs[7])*abs(d):
            ct[7]+=1; continue
        v,c=diff(11,q)
        if abs(v)>29*abs(c):
            ct[11]+=1; continue
        assert n<10**11,(q,u,d,v,c)
        todo.extend([(i*2,i+j,n*2),(i+j,j*2,n*2)])
        ct['splits']+=1
    print("boxes",ct)
    print("Either |xi7| > 2-sigma7(J) =", (2-sigs[7]).str(13), "or |xi11| > 29.")
    from extra_count import at,al,ah,rng
    assert al*Z>a("14.82") and ah*Z<a("14.86")
    for i in range(14820,14860):
        v=at(rng(i,i+1)/1000)
        assert v<a(".012") and v>a(".009")
    print("bycount row d, uncut J between 0.009 and 0.012 on [14.82,14.86].")
    print("PASS. This does not certify an exclusion on the actual static space.")

if __name__=="__main__":verify()

