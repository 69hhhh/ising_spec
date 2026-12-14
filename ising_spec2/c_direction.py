"""Three first legs with angular differences 12,20,8, plus a free fourth disk."""
from ward_pairs import z,r,S,C,mod,inv,check,val,arb,conj
import ab_geometry as a
from pathlib import Path
import sys
def sin(k):return -z(15)*S(k)/2%mod
def cos(k):return C(k)/2%mod
def sq(p):return p*conj(p)%mod
B,H=r(2),r(3)
check((1+z(12)+z(20)-H*z(11))%mod==0)
check((1+z(12)-B*z(6))%mod==0 and (1+z(20)-z(10))%mod==0)
check(((sin(20)+sin(8))*sin(2)-(sin(12)-sin(8))*B*sin(14))%mod==0)
check((r(3,7)*H**7-(H**14-7*H**12+14*H**10-7*H**8))%mod==0)
print("Three triangles, their area identity and seventh charge verified")
def dz(k,l,j):
    q=1+z(k)+z(l)
    t=sq(q)
    # derivative / i in direction of the indicated angle
    u=1+z(7*k)+z(7*l)
    dt=(z(j)*conj(q)-z(-j)*q)%mod
    w=(conj(q)**7*u-t**7+7*t**6-14*t**5+7*t**4)%mod
    d=(7*conj(q)**6*(conj(q)*z(7*j)-z(-j)*u)
       -dt*(7*t**6-42*t**5+70*t**4-28*t**3))%mod
    return w,d
h,d=dz(12,20,20)
check(h==0 and d!=0)
print("Nonzero transverse derivative at the double point",val(sq(d)).sqrt().str(10))
check(dz(12,20,12)[1]==0)
check((2-val(cos(9)))*(2-val(B*cos(5)))>val(sin(9))**2)
print("The two other divisors are not components, and the AB norm has slack")
from ab_geometry import Q,dot,point,upnorm,combinations,sys,json
O=(0,0)
S=10**7
pairs=list(combinations(range(4),2))
# x0, x1, x2 are two-vectors; r_ij their six distances; s the three centre lengths.
V=[[int(i==j) for i in range(15)] for j in range(15)]+[[0]*15]
def plus(*L):return [sum(t) for t in zip(*L)]
def neg(a):return [-x for x in a]
def mul(t,a):return [t*x for x in a]
def diff(a,b):return plus(a,neg(b))
def r(i,j):return V[6+pairs.index(tuple(sorted((i,j))))] if i!=j else V[-1]
def axis(i,e):return plus(mul(e[0],V[2*i]),mul(e[1],V[2*i+1]))
def lens():
    for k,(i,j) in enumerate(pairs):
        yield [diff(V[2*i+t], V[2*j+t] if j!=3 else V[-1]) for t in range(2)], V[6+k]
    for k,j in enumerate([2,1,0]):
        yield [plus(*(mul(-1 if i==j else 1,V[2*i+t]) for i in range(3))) for t in range(2)],V[12+k]
F=[plus(r(0,1),r(2,3)),plus(r(0,2),r(1,3)),plus(r(1,2),r(0,3))]
def base(short):
    for i,j,k in combinations(range(4),3):
        yield plus(r(i,j),r(j,k),r(k,i)),2
    if short:yield plus(V[0],V[2],neg(V[4])),Q(4,3)
def branch(p,k):
    if p=='max':
        assert k in (0,1,2)
        for i in range(3):
            if i!=k:
                yield diff(F[i],F[k]),0
                yield plus(V[12+i],F[i]),2
                yield plus(V[12+k],F[i]),2
    else:
        y,h,l=p
        assert y in range(3) and k in (0,1) and all(type(t)==int for t in p)
        e=[Q(h,S),Q(l,S)]
        assert dot(e,e)<=1 and dot(e,e)>=Q(999,1000)
        # e must have norm exactly one: normalize using rational parametrization instead.
        e=ratunit(h,l)
        i,j=[t for t in range(3) if t!=y][::1-2*k]
        def b(t):return diff(axis(t,e),r(y,t))
        yield diff(b(i),b(j)),0
        for g in range(3):
            yield plus(axis(g,e),r(y,g),mul(Q(261,200),r(y,3)),mul(Q(61,200),b(i))),2
def ratunit(h,l):
    # unit vector, close to (h/S,l/S) when the latter is nearly unit length
    if h==-S:return [Q(-1),Q(0)]
    t=Q(l,h+S)
    return [(1-t*t)/(1+t*t),2*t/(1+t*t)]
def children(p):return 3 if p=='max' else 2
def verify(proof,rules,target):
    if len(proof)==2:
        p,subs=proof
        assert len(subs)==children(p)
        return max(verify(e,rules+list(branch(p,k)),target) for k,e in enumerate(subs))
    assert len(proof)==1
    row=proof[0]
    assert all(type(v)==int for v in row) and len(row)==len(rules)+18
    cost=0
    rem=target.copy()
    for (a,b),v in zip(rules,row):
        w=Q(v,S)
        assert w>=0
        cost+=w*b
        rem=diff(rem,mul(w,a))
    vals=row[len(rules):]
    for j,((a,b),c) in enumerate(lens()):
        uv=[Q(t,S) for t in vals[2*j:2*j+2]]
        rem=diff(rem,plus(mul(uv[0],a),mul(uv[1],b),mul(-upnorm(uv),c)))
    # |x_i|<=1, r in [0,1], s in [0,2]
    return cost+sum(abs(t) for t in rem[:6])+sum(max(0,t) for t in rem[6:12])+2*sum(max(0,t) for t in rem[12:])+Q(1,10**11)
def build(q,short,err):
    import numpy as np
    import cvxpy as cp
    dirs=np.arange(-60,60)*np.pi/60
    features=np.stack([np.cos(dirs),np.sin(dirs)],1)
    def op(x):return np.asarray(x,float)
    var=cp.Variable(15)
    soc=[cp.SOC(op(c)@var,op(A)@var) for A,c in lens()]
    target=[z for v in q for z in point(v)]+[0]*9
    def dfs(G,tst,dep):
        A,B=zip(*G)
        lin=op(A)@var<=op(B)
        g=cp.Problem(cp.Maximize(op(target)@var),soc+[lin])
        g.solve(solver='CLARABEL')
        if g.value<2-float(err)-.00003:
            proof=[[round(max(0,t)*S) for t in lin.dual_value]+[round(-z*S) for a in soc for z in a.dual_value[1].ravel()]]
            b=verify(proof,G,target)
            if b+err<2:return proof
            raise Exception((float(b),g.value))
        x=var.value
        R=np.array([[np.dot(r(i,j),x) for i in range(4)] for j in range(4)])
        t=features@x[:6].reshape(3,2).T
        scores=(t[:,None,:]+R[None,:3,:3]).max(2)+1.305*R[None,3,:3]+.305*(t[:,None,:]-R[None,:3,:3]).min(2)
        a,y=np.unravel_index(scores.argmax(),scores.shape)
        v1=scores[a,y]
        v2=0
        if tst:
            ff=op(F)@x
            v2=max(x[12:]+np.minimum(ff,np.array([max(ff[1],ff[2]),max(ff[0],ff[2]),max(ff[0],ff[1])])))
        if max(v1,v2)<2.0000005 or dep>24:raise Exception(('stuck',q,short,x,g.value))
        p='max' if v2>v1 else [int(y),*(int(t*S) for t in features[a])]
        return [p,[dfs(G+list(branch(p,k)),tst and p!='max',dep+1) for k in range(children(p))]]
    return dfs(list(base(short)),True,0)
def leaves(p):return 1 if len(p)==1 else sum(map(leaves,p[1]))
def nodes():
    for i in range(20,31):
        yield 'first',i,[0,12,i],False,a.Q(22,210)**2/8
    for i in range(12,23):
        yield 'other',i,[0,i,i+8],False,a.Q(22,210)**2/4
a.nodes=nodes
a.verify=verify; a.build=build
a.file=Path('data/c_direction.json')
if __name__=='__main__':a.main()


