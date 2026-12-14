from highg60 import *
def run(W,n,name):
    W=sorted(W,key=sum,reverse=True)
    m=len(W)
    g=Mat(m,m)
    den=[]
    rows=[]
    inds=[]
    for l in range(n,0,-1):
        while len(rows)<m and (s:=sum(W[len(rows)])+2)==l:
            v,d=vec(W[len(rows)])
            rows.append(v)
            den.append(d)
            inds.append(s)
        h=len(rows)
        if h:
            Z=Mat(rows)
            u=Z*Z.transpose()
            for i in range(h):
                for j in range(i+1):g[i,j]+=u[i,j]
            del Z,u
            for i in range(h):
                a=4*(inds[i]-l+1)
                rows[i]=[x//a for x in f.L(l,-1,rows[i])]
        if l%4==0:log('term',l,h)
    check(len(rows)==m)
    def entry(i,j):return Q(24*g[max(i,j),min(i,j)],fac(inds[i]+inds[j]-1))/(den[i]*den[j])
    tab={}
    vals=[]
    for i,a in enumerate(W):
        r=[]
        for j,b in enumerate(W):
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
    Path(name).write_text(json.dumps(dict(words=W,g=vals)))
if __name__=='__main__':run(list(f.wordsat(38)),40,'tmp/exploration/gram40.json')
