"""Exact checks for the AC intersections. All rapidity angles in units pi/30."""
from ward_pairs import P,z,r,conj,check,mod,S
def sn(k):return -z(15)*S(k)/2%mod
def sq(q):return q*conj(q)%mod
A,B,C,D,F=[r(j) for j in range(1,6)]
table={3:sq(F),11:sq(B+z(4)),13:sq(D),19:sq(A+z(8)),21:sq(B),29:sq(A)}
for h,t in table.items():
    check(sq(C+z(h))==t)
    if h==29:continue
    a=sq(z(h)+z(1));b=sq(z(h)+z(-1))
    names={sq(Y).__str__():name for Y,name in ((A,'A'),(B,'B'),(C,'C'))}
    i=names.get(str(a),'-');j=names.get(str(b),'-')
    check((i,j)=={3:('C','-'),11:('-','B'),13:('B','-'),19:('-','A'),21:('A','-')}[h])
    if h in (13,21):
        k=(h-1)//2;Y=B if k==6 else A
        check(((A+z(h-1))-Y*z(k))%mod==0)
        check((C*sn(h)-sn(h+1)-sn(h-1))%mod==0)
        check((Y*sn(k+2)-sn(2)-sn(h+1))%mod==0)
    if h in (11,19):
        k=(h+1)//2;Y=B if k==6 else A
        check(((A+z(h+1))-Y*z(k))%mod==0)
        check((C*sn(h)-sn(h-1)-sn(h+1))%mod==0)
        check(t==sq(Y+z(k-2)))
    print("h",h,"fixed pair C, others",i,j)
check((C*sn(29)-sn(2))%mod==0)
check((sq(A+z(8))-sq(r(8)-F))%mod==0)
print('all AC totals and Jacobians verified')
