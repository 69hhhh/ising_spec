"""Compute G on words up to a common grade, using Majorana mode coordinates."""
from mass_matrix import f,Mat,Q,check,fac,time,json,Path
import wick,sys,math
from functools import cache
start=time.monotonic()
def log(*a):print(*a,round(time.monotonic()-start,2),flush=True)
def reducev(v,d):
    a=math.gcd(*v)
    check(a>0)
    return [x//a for x in v],Q(d)/a
raw=json.loads(Path("data/words40.json").read_text())
mem={tuple(w):reducev(v,d) for w,v,d in raw}
def vec(w):
    if w in mem:return mem[w]
    s=w[0];n=sum(w[1:])+2
    u,d=vec(w[1:])
    v,e=wick.wick(s,n,u)
    wick.subsets.cache_clear();mem[w]=reducev(v,d*e)
    log('vec',w,len(v))
    return mem[w]
def run(n):
    words=[w for w in f.wordsat(n-2) if w!=(29,29)]
    W=[];den=[]
    for w in words:
        v,d=vec(w)
        j=2+sum(w)
        z,b=reducev(f.climb(j,n,v),d*4**(n-j))
        W.append(z);den.append(b)
    log('columns',len(words),len(W[0]))
    m=len(words)
    g=Mat(m,m)
    for l in range(n+1):
        if f.x(n-l):
            Z=Mat(W)
            g+=(Z*Z.transpose())*((fac(n)//fac(l))*4**(n-l))**2;del Z
        if l<n:W=[f.L(n-l,-1,v) for v in W]
        if l%4==0:log('term',l)
    def entry(i,j):return Q(g[i,j],g[0,0])*den[0]**2/(den[i]*den[j])
    tab={}
    vals=[]
    for i,a in enumerate(words):
        r=[]
        for j,b in enumerate(words):
            z=entry(i,j)
            k=tuple(sorted(a+b))
            check(z==tab.setdefault(k,z))
            r.append(str(z))
        vals.append(r)
    ref=json.loads(Path("../ising_spec1/tmp/fusion_gram.json").read_text())
    for a,row in zip(ref["words"],ref["g"]):
        for b,z in zip(ref['words'],row):
            check(Q(z)==tab[tuple(sorted(a+b))])
    log('moments',len(tab))
    Path(f"tmp/exploration/gram{n}.json").write_text(json.dumps(dict(words=words,g=vals)))
if __name__=='__main__':run(int(sys.argv[1]))

