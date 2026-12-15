from math import comb, factorial
def solve(rows,k,p):
    piv={}
    for r in rows:
        r=[x%p for x in r]
        for j in range(k+1):
            a=r[j]
            if not a:continue
            if j==k: raise ValueError('inconsistent',len(piv),r)
            if j not in piv:
                piv[j]=[v*pow(a,-1,p)%p for v in r];break
            r=[(x-a*y)%p for x,y in zip(r,piv[j])]
    if len(piv)<k:
        print('free vars',set(range(k))-set(piv))
    x=[0]*k
    for i,w in sorted(piv.items(),reverse=True):
        x[i]=(w[-1]-sum(a*b for a,b in zip(w,x)))%p
    return x

def add(*terms):
    c=[0]*max(map(len,terms))
    for v in terms:
        for i,x in enumerate(v):c[i]+=x
    return c

def mul(*terms):
    c=[1]
    for v in terms:
        b=[0]*(len(c)+len(v)-1)
        for i,x in enumerate(c):
            for j,y in enumerate(v):b[i+j]+=x*y
        c=b
    return c

def refl(w,A,p):
    return [sum(w[i]*comb(i,j)*pow(A,i-j,p) for i in range(j,len(w)))*(-1)**j%p for j in range(len(w))]
def sub(a,b):return add(a,[-x for x in b])

def coeff(p):
    m=(p-1)//2; n=m-1;k=m+2
    s=p+2; h=(2*p+2)//3
    norm=pow((-1)**k*comb(h,k),-1,p)
    f=[(1,1,0,-1,-1,0)[i%6]*pow(3,-i-2,p)%p for i in range(n+1)]
    g=mul(f,f)
    cw=(-f[n]+(1-h)*f[n-1]+6*g[n-1]+2*g[n-2])%p
    C=h*norm*f[n]%p
    E=(-h*norm*cw*pow(m*m,-1,p))%p
    return C,E

def calc(p,verbose=False):
    a=(p+1)//6
    C,E=coeff(p)
    F=mul([3],*([-3*i,1] for i in range(-2*a,a+1)),*([-2-3*i,1] for i in range(-a,2*a)))
    F=[i%p for i in F]
    def matrix(eq,deg):
        rows=[]
        for A in [-1,2]:
            b=eq(A,[0])
            M=[sub(b,eq(A,[0]*j+[1])) for j in range(deg+1)]
            for i in range(max(map(len,M))):
                rows.append([(v[i] if i<len(v) else 0)%p for v in M]+[(b[i] if i<len(b) else 0)%p])
        return rows
    def hrow(A,v):
        H=sub(mul([A*A,-2*A,1],v),mul([0,0,1],refl(v,A,p)))
        return sub(mul([A,2],H),mul([2*A*A,-4*A],F))
    M=matrix(hrow,p+1)
    M.append([0,0,1]+[0]*(p-1)+[8*C+E*pow(2,-1,p)])
    H=solve(M,p+2,p)
    B=add(H,mul([2*C],[0,-12,-1,6,-1]))
    def grow(A,v):
        V=sub(mul([3*A,-2],v),mul([A,2],refl(v,A,p)))
        force=mul([pow(4,-1,p)],sub(B,refl(B,A,p)))
        dF=[i*F[i]%p for i in range(1,len(F))]
        S=add(refl(F,A,p),mul([A,2],refl(dF,A,p)),mul([-3],F))
        return sub(V,add(force,mul([1 if A==-1 else -pow(2,-1,p)],S)))
    M=matrix(grow,p+1)
    G=solve(M,p+2,p)
    rho=(4*C+E*pow(2,-1,p)-G[1])*pow(2,-1,p)%p
    print(p,'C,E',C,E,'E/C',E*pow(C,-1,p)%p,'F1lin',G[1],'R',rho,'R/C',rho*pow(C,-1,p)%p)
    if verbose:print('F0',F,'\nH',H,'\nG',G)
    return F,H,B,G
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        calc(abs(int(arg)),int(arg)<0)

