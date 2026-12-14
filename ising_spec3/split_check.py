"""Two large boosts split a pair into single-target moment tests, section 38."""
from itertools import combinations_with_replacement
from higher_cut import (p,root,orders,r,e,X,Y,Z,one,x,y,z,plus,mul,powers,ideal,
                        check_leading,bt,w)
mass={i:w.val(w.r(i)) for i in bt.I}
gap={1:2*w.arb(1),**{k:mass[i]+mass[j] for k,(i,j,u,v) in bt.tree.items()}}
def name(t):
    return ''.join(bt.names[j] for j in t)
def test(t,h,upto=29):
    """Set sum z = m_h and eliminate using powers modulo p. Zeros allowed."""
    if len(t)==1:
        assert e(t[0],7)!=e(h,7)
        return 0,1
    if t==(1,1,1,1):
        cols=powers([{0:r(h)},x,y,z])
        wt=(2,3,4)
    elif t==(1,1,1,2):
        cols=powers([plus(r(h),(-1,x)),y,z])
        cols={j:plus(cols[j],(e(2,j),{j:1})) for j in orders}
        wt=(1,2,3)
    elif t==(1,1,1):
        cols=powers([{0:r(h)},x,y])
        wt=(2,3,100)
    else:
        assert len(t) in (2,3)
        args=[x,y][:len(t)-1]
        last=plus(r(h),*((-1,b) for b in args))
        rec=powers([last])
        cols={j:plus((e(t[-1],j),rec[j]),*((e(i,j),{s*j:1}) for i,s in zip(t[:-1],[X,Y]))) for j in orders}
        wt=(1,1 if len(t)==3 else 100,100)
    fs=[plus(cols[j],-r(h,j)) for j in orders if j<=upto]
    return ideal(fs,wt,42)
def certify():
    if not __debug__:raise RuntimeError('Use Python without -O')
    assert p==1000081 and all(p%i for i in range(2,1001))
    assert pow(root,60,p)==1 and all(pow(root,j,p)!=1 for j in (30,20,12))
    assert all(r(i,j) for i in bt.I for j in (1,*orders))
    assert len({e(i,7) for i in bt.I})==8
    check_leading()
    assert all(mass[h]<gap[h]<5 for h in bt.I)
    count=0
    for h in bt.I:
        tests={}
        for n in range(1,5):
            for legs in combinations_with_replacement(bt.I,n):
                if legs==(h,):continue
                tot=sum(mass[k] for k in legs)
                if not tot<gap[h]:
                    if not tot>gap[h]:
                        assert sorted(legs)==sorted(bt.tree[h][:2] if h>1 else (1,1))
                    continue
                tests[name(legs)]=test(legs,h)
                if n==2:test(legs,h,13)
                count+=1
        print('target',bt.names[h],'gap',gap[h].str(10),'checks',len(tests),tests,flush=True)
    print(count,'bounded systems pass including residual pair checks to order 13.')
if __name__=='__main__':certify()
