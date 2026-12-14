"""Exact integer calculation for the E8 bootstrap. Python >= 3.10, standard library."""
from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path
import json, csv, math
from functools import cache
ROOT = Path(__file__).resolve().parent
names = " ABCDFGHJ"
I = range(1,9)
pairs = tuple(combinations_with_replacement(I,2))
edges = [(1,3),(3,5),(5,7),(7,8),(8,6),(6,2),(8,4)]
# a,b and U,V mean a(+U),b(-V) -> c, in units of pi/30.
tree = {2:(1,1,6,6), 3:(1,1,1,1), 4:(1,2,5,3), 5:(1,3,2,1),
        6:(2,2,1,1), 7:(1,5,3,1), 8:(4,4,1,1)}
words = {1:(0,)}
for c,(a,b,u,v) in tree.items():
    words[c] = tuple(j+u for j in words[a])+tuple(j-v for j in words[b])
phi = {16:1,14:1,10:-1,8:-1,6:-1,2:1,0:1}

def reduce60(poly):
    r = [0]*60
    for i,t in poly.items():
        r[i%60] += t
    for i in range(59,15,-1):
        if r[i]:
            x = r[i]
            for k,t in phi.items(): r[i-16+k] -= x*t
    return tuple(r[:16])

def mul(p,q):
    a=Counter()
    for i,s in p.items():
        for j,t in q.items(): a[i+j]+=s*t
    return a

@cache
def mass(i,shift=0):
    return reduce60(Counter(t+shift for t in words[i]))

def plus(x,y):
    return tuple(i+j for i,j in zip(x,y))

def divisors(poles):
    return tuple(poles.get(h,0) if h<30 else -poles.get(h-30,0) for h in range(60))

def action(D,word):
    return tuple(sum(D[(k-j)%60] for j in word) for k in range(60))

def blocks(D):
    assert D[0]==D[30]==0 and all(D[k+30]==-D[k] and D[k]==D[30-k] for k in range(30))
    assert min(D[1:30])>=0 and D[15]%2==0
    return {k:D[k]//(1+(k==15)) for k in range(1,16) if D[k]}

def direct(D,u):
    if D[u]!=1: return False
    h = min(u,30-u)
    # sign of 2 tan(u*pi/30) times the signs of all other blocks
    return ((u>15)+sum(m for k,m in blocks(D).items() if k>h))%2==0

def apply_all(d):
    assert not any(sum(c*d[(k+t)%60] for t,c in phi.items()) for k in range(60))
    R={}
    for i,j in product(I,repeat=2):
        R[i,j]=action(action(d,words[i]),[-a for a in words[j]])
        assert R[i,j]==action(action(d,words[i]),words[j])
        if (j,i) in R: assert R[i,j]==R[j,i]
        blocks(R[i,j])
    return R

def zero_census():
    # On an orbit h=r+2*j (0<=r<2), solve the antiperiodic recurrence.
    small=[]
    for n in range(1,5):
        for idx in combinations_with_replacement(range(15),n):
            a=Counter(idx)
            f=lambda j: a[j%15]*(-1 if (j//15)%2 else 1)
            if all(sum(c*f(j+k//2) for k,c in phi.items())==0 for j in range(15)):
                assert n==4
                small.append(idx)
    result=[]
    for r in [0,1]:
        for l in small:
            row=tuple(r+2*j for j in l)
            if row[0] and row==tuple(30-i for i in reversed(row)):
                result.append(row)
    assert len(small)==8 and result==[(1,11,19,29),(7,13,17,23)]
    return result

def check_fourier():
    # Laurent polynomials in t=exp(pi*k/30). det((t+t^-1)I-G) by tree matchings.
    d={1:1,-1:1}
    def det(nodes):
        edges0=[(a,b) for a,b in edges if a in nodes and b in nodes]
        out=Counter()
        for mask in range(1<<len(edges0)):
            vs=[x for j,p in enumerate(edges0) if mask>>j&1 for x in p]
            if len(set(vs))<len(vs): continue
            n=len(nodes)-len(vs)
            for k in range(n+1):
                out[n-2*k]+=(-1)**(len(vs)//2)*math.comb(n,k)
        return out
    den=det(list(I))
    num=mul(d,det(list(I)[1:]))
    assert Counter({j+8:c for j,c in den.items()})==Counter(phi)
    C=lambda k:{k:1,-k:1}
    A=Counter(C(15))+Counter(C(13))+Counter(C(5))+Counter(C(3))
    assert Counter(mul(C(15),num))==Counter(mul(A,den))
    assert Counter(mul(mul(C(9),C(5)),C(1)))==A
    for a,b,c in [(14,4,9),(8,2,3)]:
        assert Counter(mul(C(5),C(c)))==Counter(C(a))+Counter(C(b))
    return True

def build():
    q=Counter(mul({2:1},{24:1,18:-1,12:1,6:-1,0:1}))
    q.update(mul({0:1,6:-1},{20:1,10:-1,0:1}))
    assert q==Counter(phi)
    for i in I:
        assert mass(i)==reduce60(Counter(-s for s in words[i]))
        rhs=Counter()
        for a,b in edges:
            if i in (a,b): rhs.update(words[a+b-i])
        assert reduce60(rhs)==plus(mass(i,1),mass(i,-1))
    D=apply_all(divisors(dict.fromkeys([2,10,12,18,20,28],1)))
    for i,j in product(I,repeat=2):
        assert (-1)**sum(blocks(D[i,j]).values())==(-1 if i==j else 1)
        assert all(D[i,j][(h-1)%60]+D[i,j][(h+1)%60]==sum(
            D[a+b-i,j][h] for a,b in edges if i in (a,b)) for h in range(60))
    fs=[]
    for a,b in pairs:
        for u in range(1,30):
            for v in range(1,30-u):
                t=plus(mass(a,u),mass(b,-v))
                for c in I:
                    if t!=mass(c): continue
                    for j in I:
                        assert plus(action(D[a,j],[-u]),action(D[b,j],[v]))==D[c,j]
                    fs.append((a,b,c,u,v,D[a,b][u+v],direct(D[a,b],u+v)))
    for c,(a,b,u,v) in tree.items():
        assert (a,b,c,u,v,1,True) in fs
    assert all(any(a==i and b==j and u+v==k for a,b,c,u,v,_,_ in fs)
               for i,j in pairs for k in range(1,30) if direct(D[i,j],k))
    zeros=zero_census()
    for row in zeros:
        extra=apply_all(divisors(dict.fromkeys(row,1)))
        for a,b,c,u,v,_,_ in fs:
            for j in I:
                assert plus(action(extra[a,j],[-u]),action(extra[b,j],[v]))==extra[c,j]
    print("Two rational CDD families: signs of strip divisors and 2 x 1024 fusions PASS")
    check_fourier()
    print("Phi_60 Bezout, graph, 64 divisor functions, diagonal signs: PASS")
    print("All charge-compatible ordered-by-input fusions:",len(fs),
          "pole orders:",dict(sorted(Counter(t[-2] for t in fs).items())))
    print("Fusion checks with 8 spectators:",len(fs)*8)
    print("Zero weight <=4: 8 oriented orbit patterns, 2 reflected sets:",zeros)
    print("Schur complement and hyperbolic Fourier identities: PASS")
    return D,fs

def export(D,fs):
    out=ROOT/'data'
    out.mkdir(exist_ok=True)
    data={str(i):{str(j):blocks(D[i,j]) for j in I} for i in I}
    (out/'S.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    with (out/'vertices.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f)
        w.writerow(['a','b','c','plus','minus','angle','order','positive_simple'])
        for a,b,c,u,v,n,d in fs: w.writerow([a,b,c,u,v,u+v,n,int(d)])
    tex=[]
    for i,j in pairs:
        b=blocks(D[i,j])
        row='\\,'.join(str(k)+(f"^{{{m}}}" if m>1 else '') for k,m in b.items())
        d=r',\ '.join(rf'{u+v}{{\to}}{c}' for a,e,c,u,v,t,pos in fs if pos and (a,e)==(i,j))
        d=d or r"\text{--}"
        tex.append('{}{} & $'.format(i,j)+row+'$ & $'+d+r'$ \\')
        print(f'{i}{j}'," ".join(f"{k}^{m}" if m>1 else str(k) for k,m in b.items()))
    (out/'rows.tex').write_text('\n'.join(tex)+'\n',encoding='ascii')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('checks require Python without -O')
    export(*build())



