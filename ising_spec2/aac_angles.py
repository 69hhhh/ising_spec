"""Exact AAC incidence and derivative checks in Q(zeta_60)."""
from ward_pairs import z,r,inv,conj,check,mod,val,chi,auto,S
def sn(k):return (-z(15)*S(k)/2)%mod
def sq(q):return q*conj(q)%mod
A,B,C,D,F,G,H=[r(j) for j in range(1,8)]
def checkvec(v,w):
    check((v-w)%mod==0)
    for j in chi:check(auto((v-w)%mod,j)%mod==0)
def Q(y,h):return sq(y+z(h))
for h,m in ((2,C),(12,B),(20,A)):
    checkvec(z(h)+A,z(h//2)*m)
for h,x in [(3,F),(13,D),(21,B),(23,None),(29,A)]:
    check(Q(C,h)==(sq(x) if x else 2*A))
for h,k0 in [(19,8),(11,4)]:
    check(Q(C,h)==Q(A if h==19 else B,k0))
checkvec(z(2)+C*z(-1),F)
checkvec(z(21)+C,B*z(5))
checkvec(z(19)+C,z(1)+z(9))
checkvec(z(1)+z(21),z(11))
checkvec(z(-1)+z(19),z(9))
checkvec(z(11)+z(-1),B*z(5))
checkvec(z(22)+z(2),z(12))
checkvec(z(20)+C*z(-1),B*z(4))
checkvec(z(18)+C*z(-1),A+z(8))
checkvec(z(2)+A,C*z(1))
for p in [21,23,29]:
    check(val(1+sq(C-A)+(C-A)*(z(p)+z(-p))%mod)<1)
checkvec(C*sn(3),F*sn(2))
AA=[2,12,20]
AC=[3,11,13,19,21,29]
def fold(k):return min(k%60,(-k)%60)
def hit(h,offset,y,table):
    k=fold(h+offset)
    w=[j for j in table if Q(y,j)==Q(y,k)]
    check(w==([k] if k in table else []))
    return sum(w)
pts={}
for h in range(30):
    p=hit(h,-2,A,AA)
    q=hit(h,1,C,AC)
    check(not p*q and Q(F,h)!=0 and Q(A,h-2)!=0 and Q(C,h+1)!=0)
    if p+q:pts[h]=(p,q)
    if 0<h<30:check(val(sn(h))>0)
check(pts=={0:(2,0),2:(0,3),4:(2,0),10:(0,11),12:(0,13),14:(12,0),
            18:(0,19),20:(0,21),22:(20,0),28:(0,29)})
print('AAC pair intersections',pts)
for h,y in [(28,C),(22,D),(14,G),(4,H)]:
    check(Q(F,h)==sq(y))
for h,y,j in ((20,B,2),(18,C,7),(22,C,13)):check(Q(F,h)==Q(y,j))
for h,Y,table in ((2,B,[8,14,18,24]),(7,C,AC),(8,A,AA)):
    check(h not in table)
    check(Q(Y,h)!=0)
for q in (A,B,C,F):
    check(1<=val(q)<3 or q==A)
check(val(F)<val(1+C) and val(C)<2)
print('PASS (angles, mass identities, slopes in the mass squared coordinates)')

