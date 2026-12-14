"""Finite dependency check for the last thirteen channels. No spectral assumption is tested."""
from pathlib import Path
import csv
import bootstrap as bt
import amplitudes as amp
import windows as w

root=Path(__file__).resolve().parent
m={i:w.val(w.r(i)) for i in bt.I}
def pname(i,j):
    return ''.join(map(str,sorted((i,j))))
def over(x):
    k=int(float(x)*1000)+1
    assert k-1<x*1000<k
    return '%d.%03d'%divmod(k,1000)
def energy(t):
    return sum(m[int(i)] for i in t)
def check():
    if not __debug__:raise RuntimeError('checks require Python without -O')
    # Keep the historical section 37 tree stable even after the later results.
    pairs={pname(i,j) for i,j in bt.pairs if m[i]+m[j]>w.arb('5.95')}
    labels={k:amp.status(*map(int,k)) for k in pairs}
    assert not any(v.startswith('conditional_') for v in labels.values())
    assert {k for k,v in labels.items() if v=='spec3_high_order_draft_with_CDD'}=={'88'}
    available={pname(i,j) for i,j in bt.pairs}-pairs
    assert len(pairs)==13
    div=bt.apply_all(bt.divisors({k:1 for k in (2,10,12,18,20,28)}))
    rows=[]
    tex=[]
    cuts=set()
    prev=w.arb('5.95')
    for pair in sorted(pairs,key=lambda x:float(energy(x))):
        i,j=map(int,pair)
        candidates=[]
        for c,d in sorted({(i,j),(j,i)}):
            a,h,u,v=bt.tree[c]
            candidates.append((m[d]+m[a]+m[h],d,c,a,h,u,v))
        candidates.sort(key=lambda x:float(x[0]))
        top,d,c,a,h,u,v=candidates[0]
        if len(candidates)>1:assert top<candidates[1][0]
        low=energy(pair)
        assert prev<low<top<w.arb('9.60')
        prev=low
        assert m[a]<=m[h] or a==h
        assert low>abs(m[d]-m[h])+m[a]
        assert m[a]<m[c] and m[h]<m[c] and 0<u+v<30
        assert bt.plus(bt.mass(a,u),bt.mass(h,-v))==bt.mass(c)
        assert bt.direct(div[a,h],u+v)
        for t in (1,-1):
            assert bt.plus(bt.action(div[d,a],(u*t,)),bt.action(div[d,h],(-v*t,)))==div[d,c]
        children=sorted({pname(d,a),pname(d,h),pname(a,h)})
        assert all(x in available and energy(x)<low for x in children)
        cuts.update(children)
        row=[pair,d,a,h,c,u,v,' '.join(children),over(low),over(top)]
        print(*row)
        rows.append(row)
        tex.append(r'$%s$ & $%d$ & $%d_{%d}\,%d_{-%d}\to %d$ & $%s$ & $%s$ & $%s$ \\'
                   %(pair,d,a,u,h,v,c,','.join(children),over(low),over(top)))
        available.add(pair)
    assert len(available)==36 and max(float(energy(x)) for x in cuts)<7.19
    assert 9<2*m[8]<m[8]+2*m[4]<w.arb('9.594')<w.arb('9.595')
    print('Pair filters:',len(cuts),' '.join(sorted(cuts)))
    print('Higher cuts:',sorted(cuts & pairs))
    print('Max pair filter',max(cuts,key=lambda x:float(energy(x))))
    print('9A rank exponents',[-2,0]+[j-1 for j in w.chi])
    assert sorted(w.chi)==[7,11,13,17,19,23,29]
    with (root/'data/remaining.csv').open('w',encoding='utf-8',newline='') as f:
        out=csv.writer(f)
        out.writerow(['pair','spectator','a','b','c','u','v','lower_pairs','two_upper','three_upper'])
        out.writerows(rows)
    (root/'data/remaining.tex').write_text('\n'.join(tex)+'\n',encoding='utf-8')
    print('13 directed reductions, 26 divisor checks passed. Spectral filters not certified.')
if __name__=='__main__':check()
