"""Exact, rational tests for the magnetic cyclic subspace. No floating point branch decisions."""
from pathlib import Path
from flint import fmpq as Q,fmpq_mat as Mat
import json
def check(b):
    if not b:raise ArithmeticError("comparison failed")
raw=json.loads(Path("../ising_spec1/tmp/fusion_gram.json").read_text())
ww=[tuple(w) for w in raw["words"]]
G=Mat([[Q(x) for x in row] for row in raw["g"]])
def dec(s):
    a,b=s.split(".")
    return Q(int(a+b),10**len(b))
def getH(n):
    r=json.loads(Path(f'data/mass{n}.json').read_text())
    return [tuple(w) for w in r["words"]],Mat([[Q(x) for x in row] for row in r["H"]])
def sub(M,ix):
    return Mat([[M[i,j] for j in ix] for i in ix])
def signs(A):
    check(A==A.transpose())
    B=A.tolist()
    sig=""
    while B:
        d=B[0][0];check(d!=0)
        sig+=("-" if d<0 else "+")
        z=[x/d for x in B[0][1:]]
        B=[[x-v[0]*y for x,y in zip(v[1:],z)] for v in B[1:]]
    return sig
hmax=Q(8,15)*(dec("11.00112")+Q(1,24))
a=dec("5.32729")
def test(n,restriction,rate,upper):
    w,H=getH(n)
    ids=[i for i,v in enumerate(w) if restriction(v)]
    w=[w[i] for i in ids]
    H=sub(H,ids)
    g=sub(G,[ww.index(v) for v in w])
    sig=signs(H-dec(rate)*g)
    print('level',n,'size',len(w),'rate',rate,'mass <',upper,'LDL',sig)
    check(signs(g)=='+'*len(w) and hmax*dec(rate)<dec(upper)**2<4*a*a)
    return sig.count('-'),w,g
def usable(v):
    return all(sum(v[i:])+v[i]<=38 for i in range(len(v)))
if __name__=="__main__":
    for n,rate,top,k in [(32,'19.23105','10.64242',3),(40,'4.83482','5.33617',1),
                         (40,'12.66316','8.63595',2),(40,'19.16133','10.62311',3)]:
        j,w,g=test(n,lambda x:True,rate,top)
        check(j==k)

    w,H=getH(40)
    check(w==ww)
    ix=[i for i,v in enumerate(w) if usable(v) and len(v)<=2]
    g=sub(G,ix)
    V=g.inv()
    check(len(ix)==13)
    for k,i in enumerate(ix):
        check(V[k,k]*G[i,i]<10**16)
        if not w[i]:continue
        j=w.index((w[i][0],)+w[i]);l=w.index(w[i][1:])
        check(G[l,l]*G[j,j]<2*G[i,i]**2)
    X=Mat([[G[i,j] for j in ix] for i in range(len(w))])
    N=G-X*V*X.transpose()
    z=signs(H*hmax+40*N-dec('113.42')*G)
    check(z.count('-')==3)
    b=dec('10.652');r=dec('9.11')
    check((b*b-r*r)*Q(5,4)<40 and b*b<4*a*a)
    check(b*b-5*(b*b-r*r)*(26*10**8*Q(1,10**13))**2>dec('113.42'))
    print('mass window (9.11,10.652), normalized weight > 10^-104, LDL',z)
    J=[i for i,v in enumerate(w) if sum(v)<=31]
    R=[w.index((7,)+w[i]) for i in J]
    def block(I,K):
        return Mat([[G[i,j] for j in K] for i in I])
    t=dec('.72478146');d=dec('.002')
    C=block(J,R);check(C==C.transpose())
    D=block(R,R)/(t*t)+C*(2*d/t)+sub(G,J)*(d*d)
    Z=hmax*sub(H,J)+180000*D-169*sub(G,J)
    sig=signs(Z)
    check(sig.count('-')==3)
    ra=dec('.7247799')/t
    check(ra/64>dec('.01562'))
    check(4*a*a+180000*(d+dec('.01562'))**2>169)
    check(180000*(d+ra)**2>169)
    check(a+dec('7.70')>13)
    print('joint test at 13, scale',t,'shift',d,'penalty 180000, dimension',len(J),'LDL',sig)
    print('All rational comparisons passed.')
