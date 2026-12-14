"""E8 adjacency characterization of the no-pole CDD cone. Integer arithmetic."""
import bootstrap as b
from functools import cache
from itertools import product
from pathlib import Path
import json
import csv

J=range(8)
root=Path(__file__).resolve().parent
I=tuple(tuple(int(i==j) for j in J) for i in J)
A=tuple(tuple(int((i+1,j+1) in b.edges or (j+1,i+1) in b.edges) for j in J) for i in J)
def combine(a,r,b,s):
    return tuple(tuple(a*r[i][j]+b*s[i][j] for j in J) for i in J)
def mul(r,s):
    return tuple(tuple(sum(r[i][k]*s[k][j] for k in J) for j in J) for i in J)
Z=combine(0,I,0,I)
def vector(m,i):return tuple(x[i] for x in m)
@cache
def R(k):
    if k==0:return Z
    if k==1:return I
    return combine(1,mul(A,R(k-1)),-1,R(k-2))

def build():
    assert R(30)==Z and R(31)==combine(-1,I,0,Z)
    for k in range(1,30):
        assert R(k)==R(30-k) and all(x>=0 for row in R(k) for x in row)
    # A maps to X+1/X in the mass ring. Verify polynomial identities via
    # the three-term recurrence and multiplication, including all 64 entries.
    # R_1 e_1 ... R_5 e_1 are basis vectors 1,3,5,7,8. Solve the other entries.
    B={0:I,2:A,4:R(3),6:R(4),7:R(5)}
    B[1]=combine(1,R(7),-1,B[7])
    B[5]=mul(B[1],A)
    B[3]=combine(1,R(6),-1,B[5])
    for i in J:
        assert vector(B[i],0)==I[i]
        assert all(x>=0 for row in B[i] for x in row)
    coeff={}
    for i,j in product(J,repeat=2):
        N=vector(B[i],j)
        lhs=b.reduce60(b.mul(b.Counter(b.words[i+1]),b.Counter(b.words[j+1])))
        rhs=tuple(sum(N[s]*b.mass(s+1)[k] for s in J) for k in range(16))
        assert lhs==rhs and N==vector(B[j],i)
        assert mul(B[i],B[j])==tuple(tuple(sum(N[s]*B[s][k][l] for s in J)
                                           for l in J) for k in J)
        coeff[str(i+1)+str(j+1)]=N
    for i in J:
        assert tuple(x+y for x,y in zip(b.mass(i+1,1),b.mass(i+1,-1)))==tuple(
             sum(A[i][s]*b.mass(s+1)[k] for s in J) for k in range(16))
    # Verify independence over Q by elimination mod 101.
    rows=[list(b.mass(i+1)) for i in J]
    pivots={}
    for w in rows:
        for j in range(16):
            c=w[j]%101
            if not c:continue
            if j not in pivots:
                pivots[j]=[v*pow(c,-1,101)%101 for v in w]
                break
            w=[(x-c*y)%101 for x,y in zip(w,pivots[j])]
    assert len(pivots)==8
    scan=['11','12','13','14','15','16','24','25']
    for i,ch in enumerate(scan):assert tuple(coeff[ch])==I[i]
    print('Mass basis, 64 nonnegative products and 8-channel test:',*scan,'PASS')
    print('R30=0, R31=-1, nonnegative R1..R29 and R[k]=R[30-k]: PASS')
    for j in J:
        col=[R(k)[0][j] for k in range(1,30)]
        assert sum(col)%2==0
        print('seed',j+1,'count',sum(col),'angles',*(i for i,v in enumerate(col,1) for _ in range(v)))
        # Unit seed at integer k=1 (or a single fractional offset k+d).
        for offset in (0,1):
            D=b.divisors({k:R(k+offset)[0][j] for k in range(30)})
            assert not any(sum(c*D[(k+t)%60] for t,c in b.phi.items()) for k in range(60))
            for i in J:
                v=b.action(D,b.words[i+1])
                assert all(v[k]==R(k+offset)[i][j] for k in range(30))
    print('Integer and fractional columns, shift actions: PASS')
    return coeff

if __name__=='__main__':
    if not __debug__:raise RuntimeError('checks require Python without -O')
    coeff=build()
    (root/'data').mkdir(exist_ok=True)
    with (root/'data'/'products.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['ij']+['U'+str(i+1) for i in J])
        for key,w in sorted(coeff.items()):writer.writerow([key,*w])
    (root/'data'/'R.json').write_text(json.dumps([R(k) for k in range(31)])+'\n',encoding='utf-8')
