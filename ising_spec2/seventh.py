"""One more seventh charge on the 49 test columns. Uses the spin-7 Virasoro residue."""
from mass_matrix import f,Mat,QM,Q,check,fac,time,json,Path
def build():
    start=time.monotonic()
    data=json.loads(Path('data/words40.json').read_text())
    cache={tuple(w):(v,d) for w,v,d in data}
    words=[tuple(w) for w,v,d in data]
    W=[];den=[];n=48
    for w in words+[(7,)+w for w in words]:
        j=2+sum(w)
        if w not in cache:
            u,d=cache[w[1:]]
            q,e=f.resid(7,j-7,u)
            cache[w]=q,d*e
        v,d=cache[w]
        W.append(f.climb(j,n,v));den.append(d*4**(n-j))
        if len(W)>49:print('row',len(W),w,round(time.monotonic()-start,2),flush=True)
    g=Mat(len(W),len(W))
    for k in range(n+1):
        if f.x(n-k):
            Z=Mat(W)*((fac(n)//fac(k))*4**(n-k))
            g+=Z*Z.transpose()
        if k<n:W=[f.L(n-k,-1,v) for v in W]
    def entry(i,j):return Q(g[i,j]*den[0]**2,g[0,0]*den[i]*den[j])
    raw=json.loads(Path("../ising_spec1/tmp/fusion_gram.json").read_text())
    check([tuple(w) for w in raw["words"]]==words)
    m=len(words)
    check(all(entry(i,j)==Q(raw["g"][i][j]) for i in range(m) for j in range(m)))
    check(all(entry(i,j+m)==entry(i+m,j) for i in range(m) for j in range(m)))
    vals={name:[[str(entry(i+k,j+m)) for j in range(m)] for i in range(m)] for k,name in [(0,"shift"),(m,"square")]}
    Path("data/seventh.json").write_text(json.dumps(vals))
    print("All shifted Gram comparisons passed",round(time.monotonic()-start,2))
if __name__=='__main__':build()

