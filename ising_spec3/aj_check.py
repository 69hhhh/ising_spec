"""AJ and ADD. The spectral condition on the eighth direction is separate."""
from higher_cut import *
from itertools import combinations_with_replacement as combos

def certify():
    m={i:w.val(w.r(i)) for i in range(1,9)}
    assert m[8]<2*m[4]<w.arb('4.81')
    assert m[8]-1>2*m[4]-3 and 2*m[4]<2*w.arb('2.436')
    for i in range(1,5):
        for j in (7,11):assert (e(i,j)-e(8,j))%p
    for i in (1,2,3):
        assert triple_gcd(1,i,8).degree()==0
    assert triple_gcd(2,2,8).degree()==0
    f,col,weights=quadruple(8,1)
    assert not pivot_basis(f,weights)
    for i,k in ((1,5),(1,6),(2,5)):
        assert lower((i,k),sample([(8,1)]))==(8,9)
        assert m[i]+m[k]<2*m[4]
    print('AF, AG, BF for J: no finite solution, degree 8, pivots 9')
    print('AAJ, ABJ, ACJ, BBJ and AAAJ: no nonzero leading solution')
    for legs in ([(8,1)],[(1,2),(8,1)]):
        P=sample(legs)
        cap=2*m[4]+len(legs)-1
        print('Sample',legs,P)
        for n in range(2,6):
            used=[];unknown=[]
            for row in combos(range(1,6),n):
                first=sum(w.arb('2.436') if i==5 else m[i] for i in row)
                if first>cap:continue
                if row in ((4,4),(1,4,4)) and n==len(legs)+1:continue
                assert first<cap
                if 5 in row:
                    unknown.append(''.join('.ABCDY'[i] for i in row))
                    continue
                used.append(bounded(row,P))
            if used:print(n,len(used),max(x for x,y in used),max(y for x,y in used),unknown)
            if len(legs)==1:
                required={2:'AY BY CY',3:'AAY'}
            else:required={2:'AY BY CY DY YY',3:'AAY ABY ACY BBY',4:'AAAY'}
            assert set(unknown)==set(required.get(n,'').split())
    print('AJ checks passed. No assertion about the unknown static charges.')
if __name__=='__main__':certify()

