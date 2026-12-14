"""Small oblique cylinders. Intervals for R_D(a,b)-1, with the vacuum removed."""
from flint import arb as A,ctx
from vir8_levels import gram8, getHV, need, np, block_diag, eig, root
from functools import lru_cache
from math import floor,ceil
ctx.prec=164
w=2*A.pi()
@lru_cache(None)
def block(p):
    S=81*block_diag(*[gram8(16,p,a,24,9) for a in [0,1]])
    return getHV(16,p,24,1),S
def evaluate(y,x):
    D=(y*y+x*x).sqrt()
    g=9*(D/w)**(A(15)/8)
    gf=float(g)
    need(abs(A(gf)-g)<A("1e-14") and 0<g<4)
    s=w*w*y/D**2
    h=w*w*x/D**2
    need(s>A('7.5'))
    total=A(0);ab=A(0)
    for p in range(8):
        (_,V),S=block(p)
        H,_=getHV(16,p,24,gf)
        e=eig(H)
        low=eig(H-(gf/9)**2*S)
        cap=9-A("1.5")*g
        def bounds(j):
            l=(A(float(low[j]))-A("0.000001")-A(".00013")*(g/9)**2).min(cap)
            u=A(float(e[j]))+A("0.000001")
            need(l<u)
            return l,u
        if p==0:vl,vu=bounds(0)
        ev=A(0)
        for j in range(int(p==0),len(e)):
            l,u=bounds(j)
            ev+=(-s*(l-vu)).exp().union((-s*(u-vl)).exp())
        total+=(1+int(p>0))*(p*h).cos()*ev
        ab+=(1+int(p>0))*ev
    tail=2*(1/A(".2").sinh()+s*(A("1.5")*g+vu)-(A(".93")*s-A(".4"))*8).exp()
    return total+tail.union(-tail),ab+tail
def run():
    data=[]
    for k in range(6):
        errors=[]
        for j in range(16):
            y=A("1.25")+j*A(".15");x=k*A(".28")
            v,b=evaluate(y,x)
            need(b<A("1.e-8"))
            c=A(10)**28
            l=floor(float((v*c).lower()))-100000
            u=ceil(float((v*c).upper()))+100000
            m=ceil(float((b*c).upper()))+100000
            need(l<v*c<u and 0<b*c<m)
            data.append((k,j,l,u,m))
            errors.append((u-l)/(2*m))
        print("k",k,"largest relative half-width",max(errors),flush=True)
    (root/"data/vir8_twist.txt").write_text("".join("%d %d %d %d %d\n"%d for d in data),encoding="ascii")
if __name__=="__main__":run()

