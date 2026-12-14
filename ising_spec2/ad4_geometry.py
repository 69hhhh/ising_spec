"""Rational certificates for four disks on the AD reflection family.
Only --find needs NumPy, SciPy and CVXPY.  All verifications use integers
and fractions.  Angles are in units of pi/30.
"""
from f3_geometry import point, Q, isqrt, dot, add, sub, mul
from itertools import combinations, permutations, product
from pathlib import Path
from functools import lru_cache
import json, sys
file=Path("data/ad4_geometry.json")
DEN=10**12
pairs=list(combinations(range(4),2))
P=list(permutations(range(3)))
e=[[int(j==i) for j in range(12)] for i in range(12)]+[[0]*12]
X=[[e[i*2],e[i*2+1]] if i<3 else [e[-1],e[-1]] for i in range(4)]
r=e[6:12]; F=[add(r[i],r[5-i]) for i in range(3)]
dr=[[sub(X[i][k],X[j][k]) for k in range(2)] for i,j in pairs]
def yz(v):return [add(*(mul(t,X[i][k]) for i,t in enumerate(v))) for k in range(2)]
def combo(v,L):return add(*(mul(t,row) for t,row in zip(v,L)))
def dirx(v,j):return add(*(mul(t,row) for t,row in zip(v,X[j])))
def upper(x):
    n=dot(x,x)*DEN**2
    return Q(isqrt(n.numerator//n.denominator)+1,DEN) if n else Q(0)
def ck(b):
    if not b:raise ValueError("failed geometric certificate")
def gaps(code):
    b,c,d=2000,2618,2753
    g=[[c,c,b,c],[b,d,b,c],[c,d,b,c],[c,c,b,d],[b,d,b,d]][code]
    return g+[d,c if code<2 else b,b]
def weight(g,I):
    if len(I)==3:return g[6-sum(I)]
    if len(I)==1:return g[I[0]]
    if len(I)==2:
        return g[4+(sum(I)-1 if 0 in I else 5-sum(I))]
    return 0
def base(pk,mode):
    a,b,c=P[pk]
    yield sub(F[a],F[b]);yield sub(F[b],F[c])
    if mode=='R' or mode=='S':
        rhs=r[5] if mode=='S' else combo([Q('.603'),Q('.896')],dr[5])
        yield sub(yz([1,1,-1,-1])[0],add(r[0],rhs))
    if mode=='T':yield sub(yz([1,-1,1,-1])[1],add(r[1],r[4]))
    for i,j,k in permutations(range(4),3):
        if i>j:continue
        length=lambda u,v:r[pairs.index(tuple(sorted((u,v))))]
        yield sub(length(i,j),add(length(i,k),length(k,j)))
@lru_cache(None)
def target(h):
    a,b=point(h);u=2*point(6)[0]
    return [a,b,a+u,-b,-a,b]+[0]*6
def nodes():
    for i in range(5):
        for mode,t0,t1 in [('S',16,21),('R',16,21),('full',21,30 if i<2 else 29),('T',29,30)]:
            if mode=='T' and i<2 or mode=='R' and i>2:continue
            for k in range(t0,t1+1):
                for pk in range(6):
                    yield i,pk,mode,k
# Nonconvex refinement.  v is an extreme Lipschitz potential represented
# as a 4 x 6 integral matrix times the distance vector.
@lru_cache(None)
def valid_v(pk,flat):
    # Every difference must be <= its distance via the triangle inequalities
    # and the chosen order of the three sums of opposite lengths.
    # Tree potentials have differences of length <=3.
    rows=[flat[6*j:6*j+6] for j in range(4)]
    bounds=list(base(pk,'full'))
    for i,(a,b) in enumerate(pairs):
        for s in (1,-1):
            q=sub(mul(s,sub(rows[a],rows[b])),r[i][6:])
            if max(q)<=0:continue
            # any sum of up to three of the listed bounds is sufficient
            if not any(all(u<=v for u,v in zip(q,w)) for w in cones(pk)):return False
    return True
@lru_cache(None)
def cones(pk):
    B=[a[6:] for a in base(pk,'full')]+[[0]*6]
    return list({tuple(add(x,y,z)) for x in B for y in B for z in B})
def greedy(g,o):
    check=set()
    z=[0]*4
    for t in o:
        c=weight(g,list(check));check.add(t)
        z[t]=weight(g,list(check))-c
    return z
def terms(g,vals,o):
    z=greedy(g,o)
    L=combo(z,vals)
    errors=[]
    for k in (1,2,3):
        for I in combinations(range(4),k):
            pen=sum(z[i] for i in I)-weight(g,I)
            if pen>0:errors.append((pen,I,tuple(j for j in range(4) if j not in I)))
    return L,errors
def reduction(pk,g,data):
    flat,h,l,u,v,pairs2=data
    ck(valid_v(pk,tuple(flat)) and all(type(x)==int for x in flat) and len(flat)==24)
    ck(sorted(u)==sorted(v)==[0,1,2,3])
    w=Q(l,DEN+h) if h!=-DEN else 0
    d=[(1-w*w)/(1+w*w),2*w/(1+w*w)] if h!=-DEN else [Q(-1),Q(0)]
    p=[dirx(d,j) for j in range(4)]
    z=[combo(flat[6*j:6*j+6],r) for j in range(4)]
    a=add(*[e[-1]])
    errors=[]
    for o,s in [(u,1),(v,-1)]:
        vals=[add(x,mul(s,y)) for x,y in zip(p,z)]
        L,E=terms(g,vals,o);a=add(a,L)
        for pen,I,J in E:
            i,j=pairs2[len(errors)];ck(i in I and j in J)
            errors.append(mul(pen,sub(vals[i],vals[j])))
    ck(len(pairs2)==len(errors))
    for t in product([0,1],repeat=len(errors)):
        yield mul(Q(1,1000),sub(a,combo(t,errors) if t else e[-1])),[mul(1 if b==0 else -1,w) for b,w in zip(t,errors)]
def verify(context,cert):
    code,pk,mode,h=context
    g=gaps(code)
    def rec(lin,bounds,tree):
        if len(tree)==2:
            desc,children=tree
            choices=list(reduction(pk,g,desc))
            ck(len(choices)==len(children))
            return max(rec(lin+rules,bounds+[b],x) for (b,rules),x in zip(choices,children))
        dual,flows,vecs=tree
        ck(len(dual)==len(lin)+len(bounds) and len(vecs)==12)
        ck(all(type(x)==int and x>=0 for x in dual))
        res=target(Q(h,2)).copy();cost=Q(0)
        def take(x,w):
            nonlocal res
            res=sub(res,mul(w,x))
        for n,v in enumerate(lin+bounds):
            if n>=len(lin):cost+=Q(2*dual[n],DEN)
            take(v,Q(dual[n],DEN))
        for w,v,p,q,n0 in flows:
            ck(len(w)==len(v)==4 and all(type(t)==int for t in w+v) and not sum(w) and not sum(v))
            for t in [w,v]:
                ck(all(abs(z)<=b for z,b in zip(t,g)))
                ck(all(abs(t[0]+t[i+1])<=g[4+i] for i in range(3)))
            L=add(w,v)
            f=transport(pk,sub(w,v))
            t=[Q(p,DEN),Q(q,DEN)]
            n=max(upper(t),Q(n0,DEN))
            cost+=2000*n
            take(combo(t,yz(L)),1)
            take(combo(f,r),n)
        for i in range(6):
            t=[Q(j,DEN) for j in vecs[2*i:2*i+2]]
            take(combo(t,dr[i]),1);take(r[i],-upper(t))
        # With Lambda=1, all coordinates and distances have magnitude <=1/2.
        return cost+(sum(map(abs,res[:6]))+sum(max(0,t) for t in res[6:]))/2+Q(1,10**11)
    return rec(list(base(pk,mode)),[],cert)
@lru_cache(None)
def tr(pk,d):
    a,b=[],[]
    for i,t in enumerate(d):
        if t>0:a.append(i)
        if t<0:b.append(i)
    f=[0]*6
    pair=lambda i,j:pairs.index(tuple(sorted((i,j))))
    if min(len(a),len(b))<2:
        for i in a:
            for j in b:f[pair(i,j)]=min(d[i],-d[j])
        return f
    i,j=a;k,l=b
    if P[pk].index(min(pair(i,k),5-pair(i,k)))<P[pk].index(min(pair(i,l),5-pair(i,l))):
        x=min(d[i],-d[k])
    else:x=max(0,d[i]+d[l])
    f[pair(i,k)]=x;f[pair(i,l)]=d[i]-x
    f[pair(j,k)]=-d[k]-x;f[pair(j,l)]=d[j]+d[k]+x
    return f
def transport(pk,d):return tr(pk,tuple(d))


@lru_cache(None)
def search_data(code,pk):
    import numpy as np
    from scipy.spatial import HalfspaceIntersection
    g=gaps(code)
    E=np.eye(4);a=np.vstack([E,E[0]+E[1:]])
    b=a[:,:3]-a[:,3:]
    C=HalfspaceIntersection(np.vstack([np.c_[b,-np.array(g)],np.c_[-b,-np.array(g)]]),np.zeros(3)).intersections
    L=np.unique(np.rint(np.c_[C,-C.sum(axis=1)]).astype(int),axis=0).tolist()
    V=[(w,v) for i,w in enumerate(L) for v in L[i:]]
    Z=[add(w,v) for w,v in V]
    R=[transport(pk,sub(w,v)) for w,v in V]
    return V,np.array(Z)[:,:3]/1000,np.array(R)/1000
@lru_cache(None)
def trees(pk):
    import numpy as np
    D=np.array(dr)[:,0,:6:2]
    vv=[]
    for ij in combinations(range(6),3):
        M=D[list(ij)]
        if abs(np.linalg.det(M))<.5:continue
        for l in product([1,-1],repeat=3):
            v=np.zeros((4,6))
            v[:3,list(ij)]=np.linalg.inv(M)@np.diag(l)
            key=tuple(np.rint(v).astype(int).ravel().tolist())
            if valid_v(pk,key):vv.append(v)
    return np.array(vv)
def choose(code,pk,x):
    import numpy as np
    T=trees(pk);W=T@x[6:];g=np.array(gaps(code))
    t=np.arange(180)*np.pi/180
    q=np.stack([np.cos(t),np.sin(t)],1)
    X=np.c_[q@x[:6].reshape(3,2).T,np.zeros(len(t))]
    def get(s):
        y=X[:,None,:]+s*W[None,:,:]
        z=np.argsort(-y,axis=-1)
        d=-np.diff(np.sort(y,axis=-1)[:,:,::-1],axis=-1)
        score=g[z[:,:,0]]*d[:,:,0]+g[np.minimum(z[:,:,0]+z[:,:,1]-1,5-z[:,:,0]-z[:,:,1])+4]*d[:,:,1]+g[z[:,:,3]]*d[:,:,2]
        return score,z,y
    a,u,y=get(1);b,v,z=get(-1)
    j,n=np.unravel_index((a+b).argmax(),a.shape)
    L=[]
    for o,Y in [(u[j,n],y[j,n]),(v[j,n],z[j,n])]:
        _,err=terms(gaps(code),e[:4],o.tolist())
        for pen,I,J in err:L.append([min(I,key=lambda i:Y[i]),max(J,key=lambda i:Y[i])])
    return (a+b)[j,n]/1000,[T[n].astype(int).ravel().tolist(),*(np.rint(q[j]*DEN).astype(int).tolist()),u[j,n].tolist(),v[j,n].tolist(),L]
def find(context):
    import cvxpy as cp, numpy as np
    code,pk,mode,h=context
    V,C,R=search_data(code,pk)
    goal=np.array(target(Q(h,2)),float)
    def rec(lin,bounds,lev):
        x=cp.Variable(12);X=cp.reshape(x[:6],(3,2),order='C')
        L=cp.SOC(2-R@x[6:],C@X,axis=1)
        M=cp.SOC(x[6:],np.array(dr)[:,0,:6:2]@X,axis=1)
        U=np.array(lin+bounds,float)@x<=np.array([0]*len(lin)+[2]*len(bounds))
        p=cp.Problem(cp.Maximize(goal@x),[L,M,U])
        p.solve(solver='CLARABEL',tol_gap_abs=1.e-10,tol_gap_rel=1.e-10,tol_feas=1.e-10)
        if p.value<.99913:
            rnd=lambda z:np.rint(z*DEN).astype(int).tolist()
            dual=rnd(np.maximum(0,U.dual_value))
            a=rnd(-L.dual_value[1]/1000)
            flows=[[w,v,*l,b] for (w,v),l,b in zip(V,a,rnd(L.dual_value[0].ravel()/1000)) if l!=[0,0] or b>0]
            return [dual,flows,rnd(-M.dual_value[1].ravel())]
        b,desc=choose(code,pk,x.value)
        if b<=2.000001 or lev>12:raise RuntimeError((context,p.value,b,x.value))
        children=[rec(lin+rules,bounds+[row],lev+1) for row,rules in reduction(pk,gaps(code),desc)]
        return [desc,children]
    return rec(list(base(pk,mode)),[],0)
def main():
    best={}
    cache=Path('tmp/exploration/geo4soc.jsonl')
    if '--find' in sys.argv:
        old={tuple(k):v for k,v in (map(json.loads,cache.read_text().splitlines()) if cache.exists() else [])}
        out=[]
        with cache.open('a') as f:
            for ctx in nodes():
                z=old.get(ctx)
                if z is None:
                    z=find(ctx);f.write(json.dumps([ctx,z])+'\n');f.flush()
                out.append(z)
                if len(out)%50==0:print('generated',len(out),flush=True)
        file.write_text(json.dumps(out,separators=(',',':')))
    inp=json.loads(file.read_text())
    ck(len(list(nodes()))==len(inp))
    for p,c in zip(nodes(),inp):
        top=verify(p,c)
        # |X_i|<=1/2. Three variable unit vectors, step gamma/2
        loss=3*Q(22,210)**2/64
        if not top+loss<1:raise ValueError((p,float(top)))
        idx=p[0],p[2]
        best[idx]=max(best.get(idx,0),top+loss)
    for idx,h in best.items():print(idx,float(h))
    print(len(inp),'node certificates. Maximum with interpolation',float(max(best.values())))
if __name__=='__main__':main()



