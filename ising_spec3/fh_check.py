"""Auxiliary rank tests for mixed FH and HH below 6.85. No spectrum data."""
from itertools import combinations, combinations_with_replacement
from higher_cut import (w,bt,p,e,r,orders,X,Y,Z,one,x,y,z,plus,mul,powers,
                        derivative,minors_matrix,pivot_basis)
from dh_check import rank_witness
from dj_check import check_unit
from split_check import mass, name
a=w.arb
A,B,C,D,F,G,H,J=mass.values()

def three(h,i,k):
    # two equal i's, one k. x is k, y is the product of the i pair.
    q=plus(1,z,(-1,x))
    t=powers([q,y])
    f={j:plus((e(i,j),t[j]),(e(k,j),{j:1})) for j in orders}
    eqs=[plus({m:v for m,v in f[j].items() if m<Z},-e(h,j)) for j in orders]
    eqs.append(plus((r(i)**2,mul(x,plus(1,(-1,x)))),(r(k)**2,y),(-r(h)**2,mul(x,y))))
    cols=[{j:{m:v for m,v in derivative(f[j],u).items() if m<Z}
           for j in orders} for u in (X,Y,Z)]
    det=next(minors_matrix(cols))
    miss=[] if check_unit(eqs+[det],(1,2),52) else [1]
    print('rank 3',h,i,k,len(miss),flush=True)
    assert not miss

def four(h):
    b=[one,x,plus((r(h)**2,y)),y]
    f=powers(b)
    eqs=[plus(f[j],-e(h,j)) for j in orders]
    hs=[one]
    for j in range(1,18):
        hs.append(plus(*[((-1)**k,mul(t,hs[j-k-1])) for k,t in enumerate(b) if k<j]))
    cols=[{j:hs[j-k] for j in orders[:4]} for k in range(1,5)]
    det=next(minors_matrix(cols))
    miss=[] if check_unit(eqs+[det],(2,4),80) else [1]
    print('rank 4',h,len(miss),flush=True)
    assert not miss

def check():
    u=a('6.85')
    lo=a('2.436')
    assert u<2*lo+C and u<2*lo+2
    assert F+H<u<F+F+1
    assert H+1+lo>u and u-lo-1<a('3.415')
    assert u-1+a('.0001')<a('5.86')<a('5.865')<2*lo+1
    assert a('5.865')-1+a('.0001')<a('4.867')<2*lo
    assert u-lo<a('4.42') and u-a('4.96')<a('1.90')
    assert u-1<a('5.86') and H+F>a('6.84')
    assert 1+F-H>a('.065')
    for m in (H,J):
        assert 4*(1+F)*a('6.32')>m*m
    assert w.val(w.r(8,11))<0 and w.val(w.r(3,11))>0
    assert (H+1+F-a('6.32'))/2<a('.77') and (H+2*D-a('6.32'))/2<a('1.20')
    k=a('.77')
    assert k*a('.0055')/(1-k/H)<a('.00529') and 1-k/F>a('.739')
    assert k*a('.0055')/(1-(k/H).sqrt())**2<a('.014')
    assert k*(3*a.pi()/30)**2/2/(1-k/H)<a('.0475')
    assert 2*a('.00529')/a('.0325')+a('.095')<a('.421')
    assert a('.086')*7-a('.42')*(a('.0144')*7).sqrt()>a('.46')
    assert a('.00529')*2/a('.739')<a('.0144')
    assert ((a('.0878')*7).sqrt()+a('.00529').sqrt())**2<a('.74')
    assert a('.065')*(a('1.97')-a('.74'))/2>a('.00529')
    k=a('1.20')
    assert k*a('.0055')/(1-k/H)<a('.00956') and 1-k/D>a('.50')
    assert k*a('.0055')/(1-(k/H).sqrt())**2<a('.034')
    assert a('.00956')*2/a('.213')<a('.09')
    assert a('.0218')*23-a('.21')*(a('.016')*23).sqrt()>a('.37')
    assert 2*a('.0192')/D<a('.016')
    assert ((a('.022')*12).sqrt()+(a('.0192')/D).sqrt())**2<a('.37')
    assert a('.065')*(a('1.97')-a('.37'))/2>a('.00956')
    assert (a('.0055').sqrt()+(a('.034')/H).sqrt())**2<a('.03')
    print('Coverage, chiral signs and geometric bounds PASS')
    from higher_cut import quadruple,quad_lifts
    from fg_check import val
    _,cols,_=quadruple(5,1)
    pt=next(iter(quad_lifts(5,1)))
    assert pt==(39228,774344)
    for i in (1,2):
        for k in orders:rank_witness(i,5,[j for j in orders if j!=k])
    dets={j:val(z,*pt) for j,z in zip(combinations(orders,3),minors_matrix(cols))}
    check=[dets[tuple(j for j in orders[:4] if j!=k)] for k in orders[:4]]
    assert check==[8996,151617,852505,622358]
    print('F:AAA row deletion',pt,check)
    for h in (5,7):
        groups=[]
        for n in (2,3,4):
            for t in combinations_with_replacement(bt.I,n):
                cost=sum(mass[i] for i in t)
                if mass[h]<cost<u-lo:
                    if h==7 and cost<a('3.956'):continue
                    groups.append(name(t))
                    if n==2:rank_witness(t[0],h,orders)
        print('groups',h,groups,flush=True)
        for i in (1,2):rank_witness(i,h,orders)
        if h==5:assert set(groups)==set('AC AD AF AG BB BC BD CC CD AAA AAB AAC AAD ABB AAAA'.split())
        if h==7:assert set(groups)==set('AF AG BD CC CD AAC AAD ABB AAAA'.split())
        for i,k in [(1,3),(1,4),(2,1)]:three(h,i,k)
        four(h)
    print('PASS. No analytic assumptions or physical static data are tested.')
if __name__=='__main__':check()

