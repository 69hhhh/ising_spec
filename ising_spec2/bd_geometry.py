"""Rational certificates for the BD reflection curve. See bd_region.tex."""
from pathlib import Path
from fractions import Fraction as Q
from f3_geometry import point,add,sub
import ad4_geometry as g
from ad4_geometry import combo,dr,r,yz
import sys,json
file=Path("data/bd_geometry.json")
b,c,d,e=2000,2618,2752,2998
B=2*point(6)[0]
D=2*B*point(7)[0]
M=B*D
delta=D*point(2)[0]-B*point(3)[0]
def target(n):
    m=Q("2.4") if n==0 else M
    a=(m-delta)/2
    return [a,Q(1,2),a+delta,Q(-1,2),-a,Q(1,2)]+[0]*6
def gaps(n):
    return [[b,c,b,c,d],[d,c,d,c,d],[d,c,b,e,d],[b,e,b,e,d],
            [3400,c,b,c,3500],[b,3100,b,c,3500],[c,e,b,c,3500]][n]+[b,b]
def slope(i,j,side):
    t=Q(1001,1000) if (i,j)==(b,c) else Q(1)
    z=t/(Q(i+j,1000)-M)
    return [(round((1-2*side)*(-delta-Q(i-j,1000))*z*10**9),round(z*10**9))]
def choices(n,side):
    i,j=gaps(n)[2*side:2*side+2]
    q=slope(i,j,side)[0]
    return [q,None] if (i,j)==(b,c) else [q,(10**9,0),(-10**9,0)]
original_base=g.base
def base(pk,mode):
    yield from original_base(pk,'full')
    if mode=='full':return
    def term(q,k):
        return combo([Q(x,10**9) for x in q],dr[k]) if q else r[k]
    yield sub(yz([1,1,-1,-1])[0],add(term(mode[0],0),term(mode[1],5)))
def nodes():
    for n in (0,1,2,3,4,5,6):
        modes=['full'] if n==0 else [(u,v) for u in choices(n,0) for v in choices(n,1)]
        for mode in modes:
            for pk in range(6):yield n,pk,mode,n*2
def find(context):
    # Small outward perturbation for numerical dual search only.
    import cvxpy as cp, numpy as np
    code,pk,mode,h=context
    V,C,R=g.search_data(code,pk)
    goal=np.array(target(Q(h,2)),float)
    def rec(lin,bounds,lev):
        x=cp.Variable(12);X=cp.reshape(x[:6],(3,2),order='C')
        L=cp.SOC(2-R@x[6:],C@X,axis=1)
        M=cp.SOC(x[6:]+1.e-7,np.array(dr)[:,0,:6:2]@X,axis=1)
        U=np.array(lin+bounds,float)@x<=np.array([0]*len(lin)+[2]*len(bounds))+1.e-7
        p=cp.Problem(cp.Maximize(goal@x),[L,M,U])
        p.solve(solver='CLARABEL',tol_gap_abs=2.e-9,tol_gap_rel=2.e-9,tol_feas=2.e-9)
        if p.value<.99992:
            rnd=lambda z:np.rint(z*g.DEN).astype(int).tolist()
            a=rnd(-L.dual_value[1]/1000)
            flows=[[w,v,*l,b] for (w,v),l,b in zip(V,a,rnd(L.dual_value[0].ravel()/1000)) if l!=[0,0] or b>0]
            return [rnd(np.maximum(0,U.dual_value)),flows,rnd(-M.dual_value[1].ravel())]
        b,desc=g.choose(code,pk,x.value)
        if b<=2.000002 or lev>12:raise RuntimeError((context,p.value,b,x.value))
        return [desc,[rec(lin+rules,bounds+[row],lev+1) for row,rules in g.reduction(pk,gaps(code),desc)]]
    return rec(list(base(pk,mode)),[],0)
def main():
    g.gaps,g.target,g.base=gaps,target,base
    g.search_data.cache_clear()
    items=list(nodes())
    if '--find' in sys.argv:
        data=[]
        for k in items:
            try:
                a=find(k)
                v=float(g.verify(k,a))
                if v>.99995:print(k,v,flush=True)
            except Exception as z:
                a=None
                print(k,str(z),flush=True)
            data.append(a)
            if len(data)%30==0:print(len(data),flush=True)
        file.write_text(json.dumps(data,separators=(',',':')))
    data=json.loads(file.read_text())
    g.ck(len(items)==len(data))
    for n in range(7):
        sublist=[g.verify(k,cert) for k,cert in zip(items,data) if k[0]==n]
        t=max(sublist)
        g.ck(t<Q('.99995'))
        print(n,len(sublist),float(t))
    print(len(items),'rational certificates')
if __name__=='__main__':main()

