"""Uniform finite-circle spectral gap at all dyadic circumferences.
The input tables and the scalar heat bounds are those of ising_spec1/twist.tex.
"""
from flint import arb as A, arb_poly as Poly,ctx
from pathlib import Path
import twist as t
from shell_bounds import need,a,exp,rng,shifted
ctx.prec=192
root=Path(__file__).resolve().parent
ref=root.parent/'ising_spec1'
def configure(name):
    rows=[l.split() for l in (root/'data'/name).read_text(encoding='utf-8-sig').splitlines()]
    need(len(rows)==3 and all(len(r)==16 for r in rows))
    t.initialize(rows)
    t.Path=lambda path:ref/path
    import shell_bounds
    shell_bounds.Path=t.Path
    bands=[list(map(int,r.split())) for r in (ref/'tmp/gap_bands.txt').read_text().splitlines()]
    need(sum(k for _,_,k in bands)==11553 and min(l for l,_,_ in bands)>53000)
    return rows
def negmax(a,b,c):
    return t.qmax(-a,-b,-c)
from math import comb
bermat=[[A(comb(j,k))/comb(15,k) for k in range(j+1)] for j in range(16)]
def bquad(l,r,negative=False):
    table=[P(Poly([a(l),a(r)-a(l)])) for P in t.polys]
    def row(j):
        return [sum(w*p[k] for k,w in enumerate(bermat[j])) for p in table]
    f=negmax if negative else t.qmax
    v=f(*row(0))
    for j in range(1,16):
        v=v.max(f(*row(j)))
    return v
def cost1():
    sm=[[a(v)/10**22 for v in l.split()] for l in (ref/"tmp/twist_small.txt").read_text().splitlines()]
    need(len(sm)==16 and all(len(row)==3 and max(row)<a('1.1e-11') for row in sm))
    change=exp(a('.0164'))*sum(abs(v)*(exp(y*a('7.2e-15'))-1+a('2.001')*sm[j][k]) for j,k,y,x,v in t.nodes)/2
    L=sum(abs(v) for j,k,y,x,v in t.nodes)
    need(L<a('1e13'))
    extra=A(0)
    for p in [2,4,8]:
        extra+=L*exp(a('.0164')*p)*(exp(7*a('.008')*a('4e-11')**p)-1+a('2.001')*a('1.1e-11')**p)/(2*p)
    need(extra<a('1e-9'))
    print('norm, axis change',L.str(10),change.str(10),flush=True)
    return change+extra
def early(b,d,Ps):
    return sum(a(p)/2*(b*a('5.72')**2*exp(a('.0164')*p)+d*a('2.181')**2*exp(a('3.4e-9')*p)) for p in Ps)
def run():
    configure('tilt_gap.txt')
    # nonnegative for every momentum, no angular mesh
    need(t.z(a('5.03'))<a('1.73'))
    n=t.adaptive(0,'1.73',lambda l,r:bquad(l,r,True)<0)
    t.b=a('.0000027');t.d=a('.0000216')
    def pairs(l,r):
        bnd=t.zeta*t.qmax(*t.rows(rng(t.z(r),t.z(l))))
        return bnd<t.b+t.d*exp(-a('2.75')*(r-a('10.5')))
    n1=t.adaptive('10.06','25',pairs)
    n2=t.adaptive(0,t.z(25),lambda l,r:t.zeta*t.qmax(*t.rows(rng(l,r)))<t.b)
    def low(l,r):
        lo=-exp(a('1.25')*(a('8.65')-r))*bquad(t.z(r),t.z(l),True)
        return lo>a('.995')*exp(-80*(l-a('5.25')).max(a(0)))
    n3=t.adaptive('5.03','5.322',low)
    print("intervals",n,n1,n2,n3,flush=True)
    U=t.excite()+cost1()+early(t.b,t.d,[1,2,4,8])
    print('U_1 through U_16',U.str(10),flush=True)
    need(U<a('.05') and 16*U<a('.995'))
    theta=16*U/a('.995')+16*a('2.181')*exp(a('3.4e-9')*8-76*a('.072'))
    print('scaled remainder at 16',theta.str(10),flush=True)
    need(theta<1 and 5*theta<exp(80*a('.021')))
    print('PASS: gap >5.229')
if __name__=='__main__':run()


