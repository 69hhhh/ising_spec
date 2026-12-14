"""Evaluate the minimal matrix or specified finite CDD examples, away from poles.

Usage: python -B amplitudes.py 1 2 0.7
       python -B amplitudes.py 2 7 0.7 --column 1 8 0 --column 4 10 0.35
       python -B amplitudes.py --check
This is double precision. For exact divisors run bootstrap.py.
"""
from pathlib import Path
import argparse
import cmath
import csv
import math
import json
from itertools import product
from functools import lru_cache

ROOT=Path(__file__).resolve().parent
table=json.loads((ROOT/'data/S.json').read_text(encoding='utf-8'))
angle=math.pi/30
labels=' ABCDFGHJ'
inherited={'11','12','13','15','22','26'}
extended={'23','14','24','16','25','33','34','35','44','36','45','46','55','56','66'}
size=range(1,9)
def status(i,j):
    k=str(min(i,j))+str(max(i,j))
    if k in inherited: return 'spec2_with_CDD'
    if k in extended: return 'spec3_draft_with_CDD'
    if k in {'17','27','37','47','57','67'}: return 'spec3_embedded_draft_with_CDD'
    if k in {'18','28','38','48','58','68'}: return 'spec3_approximation_draft_with_CDD'
    if k in {'77','78'}: return 'spec3_disc_draft_with_CDD'
    if k=='88': return 'spec3_high_order_draft_with_CDD'
    raise ValueError('unknown channel')

def minimal(i,j,w):
    """Compute the rational block product for indices 1 through 8."""
    if i not in size or j not in size:raise ValueError('indices must be in 1..8')
    sign=1 if complex(w).real>=0 else -1
    t=cmath.exp(-sign*w)
    z=sign*(1-t*t)
    ans=1+0j
    for key,power in table[str(i)][str(j)].items():
        v=2j*t*math.sin(int(key)*angle)
        ans*=((z+v)/(z-v))**power
    return ans

@lru_cache(None)
def cdd_data():
    R=json.loads((ROOT/'data/R.json').read_text(encoding='utf-8'))
    with (ROOT/'data/products.csv').open(encoding='utf-8',newline='') as f:
        items=csv.reader(f)
        next(items)
        C={row[0]:tuple(map(int,row[1:])) for row in items}
    return R,C

@lru_cache(None)
def cdd_blocks(i,j,seed,d):
    # One basic column, or a pair displaced by +/-d in angle units.
    if i not in size or j not in size or seed not in size or not 0<=d<1:
        raise ValueError('indices and seed must be 1..8, displacement in [0,1)')
    R,C=cdd_data()
    pair=C[str(i)+str(j)]
    blocks=[]
    for h in range(1,16):
        n=sum(pair[a]*R[h][a][seed-1] for a in range(8))
        if n==0:continue
        if h==15:
            if d==0 and n%2:raise ArithmeticError('odd central divisor')
            blocks.append((15-d,n if d else n//2))
        elif d:blocks.extend(((h-d,n),(h+d,n)))
        else:blocks.append((h,n))
    return tuple(blocks)

def candidate(i,j,w,columns=()):
    """A formal candidate only. Each (seed,x,d) sets one basic column or shifted pair."""
    out=minimal(i,j,w)
    for seed,x,d in columns:
        if not math.isfinite(x) or x<=0:raise ValueError('x must be positive and finite')
        for v in (w-x,w+x):
            # Equivalent to the inverse sinh block, evaluated with bounded exponentials.
            sign=1 if complex(v).real>=0 else -1
            t=cmath.exp(-sign*v)
            z=sign*(1-t*t)
            for h,n in cdd_blocks(i,j,seed,d):
                a=2j*t*math.sin(h*angle)
                out*=((z-a)/(z+a))**n
    return out

def winding(i,j,columns=()):
    out=-sum(table[str(i)][str(j)].values())
    return out+sum(2*n for seed,x,d in columns for _,n in cdd_blocks(i,j,seed,d))

def strength(columns):
    # lambda in section 15. Each inverse block represents two reflected zeros.
    return 8*sum(math.exp(-x)*n*math.sin(h*angle) for seed,x,d in columns
                 for h,n in cdd_blocks(1,1,seed,d))

def check():
    if not __debug__: raise RuntimeError('checks require Python without -O')
    assert len(table)==8 and all(len(row)==8 for row in table.values())
    B=2*math.cos(6*angle); C=2*math.cos(angle); D=2*B*math.cos(7*angle)
    mass=[0,1,B,C,D,2*B*math.cos(4*angle),B*C,B*D,C*D]
    counts={}
    for i in size:
        for j in range(i,9):
            lab=status(i,j)
            counts[lab]=counts.get(lab,0)+1
            assert lab.startswith('spec3_high_order_')==(i==8)
    assert counts==dict(spec2_with_CDD=6,spec3_draft_with_CDD=15,
                        spec3_embedded_draft_with_CDD=6,spec3_approximation_draft_with_CDD=6,
                        spec3_disc_draft_with_CDD=2,spec3_high_order_draft_with_CDD=1)
    assert status(5,5)=='spec3_draft_with_CDD' and status(3,7)=='spec3_embedded_draft_with_CDD'
    with (ROOT/'data/channels.csv').open('w',encoding='utf-8',newline='') as f:
        rows=csv.writer(f)
        rows.writerow(['i','j','pair','threshold_over_m1','identification_before_CDD_removal','reference','minimal_blocks','range_without_extra_static_exclusions'])
        for i in size:
            for j in range(i,9):
                k=str(i)+str(j)
                ref={'56':'44-47','66':'44-47','55':'34','45':'18','46':'18','36':'13'}.get(k)
                if j==7 and i<=6:ref='57-63'
                if j==8 and i<=6:ref='57-60,63,75,77-82'
                if i>=7:ref='92-112,114-122' if i==8 else '85-88,92-95'
                if not ref:ref='spec2' if k in inherited else ('3-5' if k in extended else '11 (algebra), 37-43 (conditional)')
                blocks=' '.join('[%s]'%h+('^%d'%n if n!=1 else '') for h,n in table[str(i)][str(j)].items())
                rows.writerow([i,j,labels[i]+labels[j],format(mass[i]+mass[j],'.10f'),status(i,j),ref,blocks,
                               'full axis'])
    checks=[]
    for i,j in product(size,repeat=2):
        assert table[str(i)][str(j)]==table[str(j)][str(i)]
        assert minimal(i,j,0)==(-1 if i==j else 1)
        for u in [0.37,1.41,4.86]:
            checks.append(abs(abs(minimal(i,j,u))-1))
            checks.append(abs(minimal(i,j,u)-minimal(i,j,1j*math.pi-u)))
    with (ROOT/'data/vertices.csv').open(encoding='utf-8',newline='') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==128
    assert sum(int(r['positive_simple']) for r in rows)==66
    worst=0
    for row in rows:
        i,k,c,u,v=(int(row[q]) for q in ('a','b','c','plus','minus'))
        assert u+v==int(row['angle'])
        assert abs(mass[i]*cmath.exp(1j*u*angle)+mass[k]*cmath.exp(-1j*v*angle)-mass[c])<1.e-13
        for j in size:
            for w in [1.9,2.7+0.12j]:
                a=minimal(j,i,w-1j*u*angle)*minimal(j,k,w+1j*v*angle)
                b=minimal(j,c,w)
                worst=max(worst,abs(a-b)/max(1,abs(a),abs(b)))
    assert worst<1.e-11 and max(checks)<1.e-11
    extra=[]
    for seed,d in product(size,(0,0.37,0.5)):
        cols=((seed,10,d),)
        for i,j in product(size,repeat=2):
            assert winding(i,j,cols)>=int(i==j)
            a=candidate(i,j,9.71,cols)
            extra.extend((abs(abs(a)-1),abs(a-candidate(i,j,1j*math.pi-9.71,cols))))
        for row in rows:
            i,k,c,u,v=(int(row[q]) for q in ('a','b','c','plus','minus'))
            for j in size:
                w=9.51+0.01j
                a=candidate(j,i,w-1j*u*angle,cols)*candidate(j,k,w+1j*v*angle,cols)
                b=candidate(j,c,w,cols)
                extra.append(abs(a-b)/max(1,abs(a),abs(b)))
    assert max(extra)<1e-10
    print('24 finite CDD examples, winding, crossing and 24576 fusion comparisons PASS',max(extra))
    print('Matrix status by unordered channel:',counts)
    print('64 entries, 128 mass triangles, 66 direct simple poles PASS')
    print('Unitarity/crossing max error',max(checks))
    print('2048 numerical bootstrap comparisons, worst error',worst)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--column',nargs=3,action='append',default=[],metavar=('SEED','X','D'),
                        help='formal finite CDD column (1..8, x>0, 0<=d<1), repeatable')
    parser.add_argument('inputs',nargs='*')
    args=parser.parse_args()
    if args.check:check()
    elif len(args.inputs)==3:
        i,j=map(int,args.inputs[:2])
        print('S*_ij =',minimal(i,j,complex(args.inputs[2])))
        columns=[(int(s),float(x),float(d)) for s,x,d in args.column]
        if columns:
            print('Formal finite CDD example =',candidate(i,j,complex(args.inputs[2]),columns))
            print('lambda =',strength(columns))
            if strength(columns)>=.04:print('Outside the necessary lambda < 0.04 bound.')
        print('Phase winding of displayed candidate:',winding(i,j,columns))
        print('Identification status before CDD removal:',status(i,j))
        print('Minimality relies on the research argument in sections 28-31.')
        if columns:print('Nonempty examples illustrate algebraic freedom only.')
    else:parser.error('supply i j w, or --check')


