"""Short-time four point bound. Verify using rational arithmetic alone.
Use --find to regenerate candidate coefficients (requires cvxpy).
"""
from fractions import Fraction as Q
import sys,json,itertools as it
from math import isqrt
from pathlib import Path
file=Path(__file__).with_name('data')/'f3_geometry.json'
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mul(t,a):return [t*x for x in a]
def add(*aa):return [sum(g) for g in zip(*aa)]
def sub(a,b):return add(a,mul(-1,b))
a,b,c,z=vecs=[[int(i==j) for i in range(3)] for j in range(4)]
def inequalities(j):
    # linear coefficients of time components, list of norm terms, upper bound
    for i,l,k in it.combinations(vecs,3):
        yield z,[(1,sub(i,l)),(1,sub(l,k)),(1,sub(k,i))],2
    yield add(a,b,mul(-1,c)),[],Q(4,3)
    r=Q(61,200) if j==2 else Q(61,100)
    for x in (a,b):
        yield add(x,mul(r,vecs[j])),[(1,sub(x,c)),(1+r,c)],2+(r if j!=2 else 0)
def directions():
    # angles in units pi/30
    for h in (0,2,4,6,8,10):
        yield 'middle', [Q(-h,2),Q(h,2),20-Q(h,2)]
        yield 'outer', [Q(-h,2),Q(h,2),20+Q(h,2)]
    for k in (0,5,10):
        yield 'parallel',[0,0,30-k]
DEN=10**7
def find(q,j):
    import numpy as np,cvxpy as cp
    def rnd(t):return round(DEN*float(t.value))
    cons=[];d=[];cost=0
    co=cp.Constant(np.zeros((3,2)))
    for e,terms,rhs in inequalities(j):
        w=cp.Variable(nonneg=True)
        co+=w*np.outer(np.array(e,float),[1,0])
        cost+=w*float(rhs)
        y=[]
        for k,l in terms:
            u=cp.Variable((1,2))
            cons.append(cp.norm(u,'fro')<=float(k)*w)
            co+=np.array(l,float)[:,None]@u
            y.extend([u[0,0],u[0,1]])
        d.append([w]+y)
    phi=np.array(q,float)*np.pi/30.
    cons.append(co==np.stack([np.cos(phi),np.sin(phi)],1))
    cp.Problem(cp.Minimize(cost),cons).solve(solver='CLARABEL')
    return [list(map(rnd,row)) for row in d]
# rational trigonometry: 0<pi-3.14159265358979<1e-14, order 30
def point(x):
    t=Q(x)*Q('3.14159265358979')/30
    y=[Q(1),Q(0)]; term=1
    for n in range(1,31):
        term*=t/n
        y[n%2]+=(-1)**(n//2)*term
    assert 0<=abs(t)<Q(16,5) and abs(term*t/31)<Q(1,10**15)
    return y
def upnorm(x):
    t=dot(x,x)*DEN**2
    return Q(isqrt(t.numerator//t.denominator)+1,DEN)
def check(q,j,proof):
    ineq=list(inequalities(j))
    assert len(proof)==len(ineq)
    res=list(map(point,q))
    cost=0
    for row,(e,terms,rhs) in zip(proof,ineq):
        assert all(type(n)==int for n in row) and len(row)==1+2*len(terms)
        w,*data=[Q(n,DEN) for n in row]
        w=max([0,w]+[upnorm(data[2*i:2*i+2])/k for i,(k,l) in enumerate(terms)])
        cost+=w*rhs
        for t in range(3):
            res[t][0]-=w*e[t]
            for i,(k,l) in enumerate(terms):
                res[t]=sub(res[t],mul(l[t],data[2*i:2*i+2]))
    return cost+sum(map(upnorm,res))+Q(1,10**11)
def main():
    if '--find' in sys.argv:
        file.write_text(json.dumps([[find(q,j) for j in range(3)] for _,q in directions()]),encoding='ascii')
    proofs=json.loads(file.read_text('ascii'))
    assert len(proofs)==len(list(directions()))
    for (name,q),p in zip(directions(),proofs):
        assert len(p)==3
        high=max(check(q,j,p[j]) for j in range(3))
        # interpolation error: sum of three unit-speed terms or a single term
        if name!='parallel':
            err=3*Q(22,210)**2/8
            assert high<Q(1974,1000)
        else:
            err=Q(22,42)**2/8
            assert high<Q(1834,1000)
        assert high+err<Q(198,100)
        print('%-8s'%name, list(map(float,q)), 'node upper %.8f plus %.8f'%(high,err))
    print('Verified: short time exponent < 1.98 for normalized shapes.')
if __name__=='__main__':main()
