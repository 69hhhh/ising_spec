"""Cyclotomic equalities and strict convergence tests for the six BG values.
No assertion about analytic continuation or operator identities is tested here.
"""
from ward_pairs import check,r,z,val,conj,mod,auto,chi,arb
from bg_angles import fold,aa,ab,bb
from itertools import combinations

def match(a,b):
    check((a-b)%mod==0)
    for j in chi:
        check((auto(a,j)-auto(b,j))%mod==0)
        check((auto(conj(a),j)-auto(conj(b),j))%mod==0)

def leg(t):
    return r(t[0])*z(t[1])%mod

def sumleg(t):
    return sum(leg(x) for x in t)%mod

def gaps(i,j,h,y,x1,x2):
    c=arb('2.618') if j==4 else 1+val(r(3)) if j==5 else arb(2)
    a=(2+c-arb(y))/2
    x=arb(x1);t=arb(x2)
    angle=h*arb.pi()/30
    b=val(r(i));d=val(r(j))
    lo=min(a-(x*x+t*t).sqrt(),2-a-((b*angle.cos()-x)**2+(b*angle.sin()-t)**2).sqrt(),
           c-a-((d+x)**2+t*t).sqrt())
    check(lo>arb('.001'))
    print(i,j,h,'slack',lo.str(8))

def main():
    for i,j,h,y,p,q in [
        (1,2,18,'2','-.81','.35'),(1,2,24,'2','-.81','.35'),
        (1,3,25,'2','-.995','0'),(1,4,27,'2','-1.2','.1'),
        (2,2,20,'2','-.81','.466'),(2,4,23,'2','-1.202','.45'),
        (1,5,26,'2.4','-1.28','.18')]:
        gaps(i,j,h,y,p,q)
    for i,h,j,k,y,t in [
        (1,20,1,0,1,10),(1,12,1,0,2,6),(1,2,1,0,3,1),
        (2,24,1,0,1,18),(2,18,1,0,2,12),(2,14,1,0,3,9),(2,8,1,0,4,5),
        (1,3,3,0,5,1),(1,21,3,0,2,5),(1,13,3,0,4,4),
        (1,17,4,0,4,4),
        (2,24,2,0,1,12),(2,20,2,0,2,10),(2,14,2,0,4,7),
        (2,8,2,0,5,4),(2,2,2,0,6,1),
        (2,5,4,0,7,2),(1,4,5,0,7,1),
        (2,25,6,0,3,4),(2,19,6,0,5,5),(2,13,6,0,7,4),
        (2,3,6,0,8,1)]:
        try:match(sumleg([(i,h),(j,k)]),leg((y,t)))
        except ArithmeticError:
            print('failed',i,h,j,k,y,t,[t0 for t0 in range(30) if sumleg([(i,h),(j,k)])==leg((y,t0))])
            raise
    match(sumleg([(3,2),(3,-2)]),r(7))
    poles={(1,1):aa,(1,2):ab,(2,2):bb}
    def incidence(triple,expected):
        check(sumleg(triple)!=0)
        got=[]
        for a,b in combinations(triple,2):
            check(sumleg([a,b])!=0)
            ang=fold(a[1]-b[1])
            if ang in poles[tuple(sorted([a[0],b[0]]))]:got.append(ang)
        check(sorted(got)==sorted(expected))
    incidence([(1,14),(1,6),(1,-6)],[12,20])
    incidence([(1,13),(1,1),(1,-1)],[2,12])
    incidence([(1,17),(2,3),(1,-5)],[14,8])
    incidence([(1,3),(2,3),(2,-5)],[8,8])
    for h,t in [(24,18),(20,14),(14,8),(8,14),(12,18)]:
        incidence([(2,h),(1,6),(1,-6)],[12,t])
    for h,t in [(25,[24]),(23,[24]),(21,[20]),(19,[18,20]),(13,[12,14])]:
        incidence([(2,h),(2,1),(2,-1)],[2]+t)
    check((r(5)**7-r(5,7))%mod!=0)
    print("PASS")
if __name__=='__main__':main()

