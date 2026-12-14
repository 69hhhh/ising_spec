"""Univariate and bivariate exact elimination in Z[zeta60]."""
from functools import lru_cache
from time import perf_counter
from flint import fmpz_mpoly_ctx as CT
from ward_pairs import check,r,z,mod,inv,chi,conj
from af_known import prime,root,red
K=CT.get(('v','t','w','e'))
v,t,w,e=K.gens()
def co(x):return K.from_dict({(0,0,0,i):int(a) for i,a in enumerate(x.coeffs()) if a})
phi=co(mod)
def y(i,j):return co(r(i,j))
def rc(i,j):return co((r(i,j)*inv((r(i)**j)%mod))%mod)
def base(k):
    L=y(6,1)+y(2,1)*w-v
    d=(w*y(6,1)+y(2,1))*v-w*y(k,1)**2
    return L,d%phi
def goal(j):return y(2,j)*w**j+y(6,j)
def four(k,upto=17):
    L,d=base(k)
    ts=v*t*w
    a=[3+v*0,L,(L*L-2*t*d)%phi]
    f={}
    for j in range(3,upto+1):
        a.append((L*a[-1]-t*d*a[-2]+ts*a[-3])%phi)
        if j in chi:f[j]=a[-1]+rc(k,j)*v**j-goal(j)
    return f

def ct(f):
    a=[{} for i in range(f.degrees()[1]+1)]
    for (i,j,k,l),q in f.to_dict().items():a[j][i,0,k,l]=q
    return [K.from_dict(g) for g in a]
def det(a,b):
    m,n=len(a)-1,len(b)-1
    # subset DP skipping all zero products
    @lru_cache(None)
    def go(U):
        s=U.bit_count()
        if not s:return 1+0*v
        i=m+n-s
        A=a if i<n else b
        sh=i if i<n else i-n
        sign=1
        z=0*v
        for k in range(m+n):
            if U>>k&1:
                if sh<=k<sh+len(A) and A[k-sh]:
                    z+=sign*A[k-sh]*go(U^(1<<k))
                sign=-sign
        return z%phi
    ans=go((1<<(m+n))-1)
    print(go.cache_info(),flush=True)
    go.cache_clear()
    return ans
def test(k):
    f=four(k)
    s=perf_counter()
    for j in (11,13,17):
        q=det(ct(f[7]),ct(f[j]))
        print(k,j,q.degrees(),len(q),perf_counter()-s,flush=True)
if __name__=='__main__':test(1)

from ward_pairs import P
def dic(f):
    q={}
    for (i,j,k,l),x in f.to_dict().items():
        check(j==0)
        if (i,k) not in q:q[i,k]=[0]*16
        q[i,k][l]=x
    return {t:P(c) for t,c in q.items()}
def dquo(f,g):
    f=f.copy()
    a,b=max(g)
    d=inv(g[a,b]);res={}
    for i in range(max(k[0] for k in f),a-1,-1):
        while True:
            V=[k for (j,k),u in f.items() if i==j and u]
            if not V:break
            for k in sorted(V,reverse=True):
                if not f[i,k]:continue
                x,y=i-a,k-b
                check(y>=0)
                s=res[x,y]=(f[i,k]*d)%mod
                for (l,r0),z0 in g.items():
                    key=x+l,y+r0
                    f[key]=f.get(key,P([]))-(s*z0)%mod
                    check(key<=(i,k))
    check(not any(f.values()))
    return res
def depo(f):
    return {(i,k):[int(x) for x in l.coeffs()] for (i,k),l in f.items() if l}
def generate(k):
    import pickle
    f=four(k)
    L,d=base(k)
    D=dic(d)
    Q=dic((L*d-v*w)%phi)
    s=perf_counter()
    Q0=[]
    for j,n in [(11,3),(13,4),(17,5)]:
        q=dic(det(ct(f[7]),ct(f[j])))
        for i in range(n):q=dquo(q,D)
        for i in range(3):q=dquo(q,Q)
        print('done',k,j,len(q),perf_counter()-s,flush=True)
        Q0.append(depo(q))
    with open('tmp/exploration/bgq%d.pkl'%k,'wb') as file:pickle.dump(Q0,file)

