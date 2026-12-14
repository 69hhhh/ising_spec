"""Arb verification of the fifth pole exclusion with the 49 + 71 word tests."""
from two_bands import read,G,hmax,ww,dec,check,arb as B,arb_mat as M,ctx
from ab_bound import mul,at,identity
from math import comb,prod
from pathlib import Path
import json
ctx.prec=832
u=(1+B(5).sqrt())/2
D=2*u*(7*B.pi()/30).cos()
C=2*(B.pi()/30).cos()
T=(1+D)**2
lam=(1-D)**2/T
n=len(ww)
ix=[i for i,w in enumerate(ww) if (7,)+w not in ww]
words=ww+[(7,)+ww[i] for i in ix]
N=len(words)
def grams():
    C0,S0,H=read()
    check(n==49 and N==71)
    G7=M([[G[i,j] if i<n and j<n else
           C0[i,ix[j-n]] if i<n else C0[j,ix[i-n]] if j<n else
           S0[ix[i-n],ix[j-n]] for j in range(N)] for i in range(N)])
    return M(hmax*H-28*G),G7
def covariance(g):
    ix=[(j,words.index(w[1:])) for j,w in enumerate(words) if w and w[0]==7]
    r=B('.72478146')*B('1.0000000325')
    t=B('.0000022')
    p=B('.929895')
    check(abs(r-B('.72478146'))+B('.00000148')<t*r and len(ix)==n)
    E=M([[int(k==0) for k in range(N)]]+[[int(k==i)-r*int(k==j) for k in range(N)] for i,j in ix])
    F=M([[0]*N]+[[r*int(k==j) for k in range(N)] for i,j in ix])
    V=g*E.transpose()*(E*g*E.transpose()).inv()
    c=M([[V[i,0]] for i in range(N)])
    R=g-V*E*g
    H=V*F*t
    nom=c*c.transpose()
    err=M(N,N); W=identity(N)
    a=[B('.50'),B('.45')]+[B('.05')/8]*8
    for j in range(5):
        err+=W*R*W.transpose()*((1/p-1)/a[2*j])
        W=W*H
        err+=W*(nom if j<4 else g/p)*W.transpose()/a[2*j+1]
    return nom,err
def average(d):
    a,b=[B(1),(1-D**2)/T],[B(0),1/T]
    L=[[B(1)],[x/2 for x in a]]
    for k in range(2,2*d+1):
        w=mul(a,L[-1])
        for j,v in enumerate(mul(b,L[-2])):w[j]-=v
        L.append(w)
    return M([row+[0]*(2*d+1-len(row)) for row in L])
def polys():
    ctx.prec=832
    H,G7=grams()
    weights=[M(row)/B(10)**82 for row in json.loads(Path('data/ad5_rows.json').read_text())]
    Q=[a.transpose()*a for a in weights]
    val=sum(q[i,j]*g[i,j] for q,g,d in zip(Q,[H,G7],[n,N]) for i in range(d) for j in range(d))
    print('budget',val.str(14),flush=True)
    check(B('.999')<val<1)
    cov=covariance(G7)
    h=45
    mat=[]
    for w in words:
        p=[B(1)]
        for j in w:
            r=4*(B.pi()*j/5).cos()*(B.pi()*7*j/30).cos()/D**j
            b=[r*comb(j,i)*(-1)**i for i in range(j+1)]
            b[j]+=1
            p=mul(p,b)
        mat.append(p+[0]*(h+1-len(p)))
    ans=[]
    for d,q in zip([n,N],Q):
        check(q.ncols()==d)
        P=M(mat[:d])
        for x in cov:
            J=M([[q[i,j]*x[i,j]/val for j in range(d)] for i in range(d)])
            R=P.transpose()*J*P
            ans.append([sum(R[j,i-j] for j in range(h+1) if 0<=i-j<=h) for i in range(2*h+1)])
    A=M(ans)*average(h)
    return [list(reversed(r)) for r in A.tolist()]
def charts(rows,h=128):
    def around(row,c):
        q=row[:]
        for i in range(1,len(row)):
            for j in range(len(row)-i):q[j+1]+=q[j]*c
        return q
    return [(c,[around(row,c) for row in rows]) for c in [B(2*k+1)/(2*h) for k in range(h)]]
def z(s):
    v=(1-s/T).sqrt()
    return (1-v)/(1+v)
def dist(p,q):return (p-q)/(1-p*q)
def integrate(P,m=16384):
    ps=[z(x*x) for x in (u,C,D,(1+D**2).sqrt(),u*C)]
    ctx.prec=152
    L=[B(0),B(0)];maxerr=B(0)
    for i in range(m):
        t=B.pi()*B(i).union(B(i+1))/m
        v=(t/2).cos()**2
        a,rows=P[max(0,min(len(P)-1,int(float(v.mid())*len(P))))]
        y,e,z0,f=[at(row,v-a) for row in rows]
        w=1-28*v/(B("5.32729")**2*T)
        k=v/(B("5.33617")**2*T)
        Y=y*w+z0*k
        E=e*w+f*k
        if not Y>0:raise ArithmeticError(("nominal",i,Y))
        maxerr=max(maxerr,(E.upper()/Y.lower()).sqrt().upper())
        logs=(Y*B(675*81)/8*(2*B.pi())*D/T/(1-lam*v).sqrt()).log()
        c=t.cos()
        for j,p in enumerate(ps[:2]):
            L[j]+=logs*(1-p*p)/(1+p*p-2*p*c)/m
    print('maximum error',maxerr.str(12))
    check(maxerr<B(".005"))
    L=[(v/2).exp()*((1+x)/2).sqrt()*B(".995") for x,v in zip(ps,L)]
    v=[]
    for j,(x,o,R) in enumerate(zip(ps,L,[B('.67118'),B('8.2406')])):
        k=o*R*prod(abs(dist(x,p)) for i,p in enumerate(ps) if i!=j)/(
            4*T*(1-x)/(1+x)**3*x*(1-x*x))
        print('coefficient',j,k.str(11))
        v.append(k)
    a,b=ps[:2]
    check(v[0]<B('.01758') and v[1]>B('.06992'))
    for c in [B(1)]:
        upper=(1/(1-b*b)+c*c/(1-a*a)-2*c/(1-a*b)).sqrt()
        odd=B(".001")*((dist(b,z((D-1)**2))/(1-b*b)).sqrt()+c*(dist(a,z((D-1)**2))/(1-a*a)).sqrt())
        lower=v[1]*B(".86")-c*v[0]*B("1.001")
        check(upper<B(".04065") and odd<B(".000374") and lower>B(".04245"))
        print("c",c.str(6),"even",upper.str(10),"odd",odd.str(10),"required",lower.str(10))
if __name__=='__main__':integrate(charts(polys()))


