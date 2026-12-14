from null import *
from scipy.special import roots_legendre,eval_jacobi
@cache
def C(i,j):
    return prim(i).T@(l(j,i-j)@prim(j))
def Jac(i,j,x):
    if i==j:return x**(j-1)*(x+j*(1-x))
    h=j-i
    c=fac(h-2)*math.sqrt(fac(2*j-1)*fac(2*i-1))/(fac(h+1)*fac(h+2*i-3))
    return c*x**(i-1)*(1-x)**3*eval_jacobi(h-2,2*i-1,3,1-2*x)
def get(n,v,x,w=None):
    m=np.zeros((len(f.x(n)),len(x)))
    for j in range(2,n+1):
        if not prim(j).size:continue
        if j==2 or j>3:m[pos(j)]+=np.outer(v[pos(j)],Jac(j,j,x))
        for i in range(2,j-1):
            if not prim(i).size:continue
            m[pos(i)]+=np.outer(C(i,j)@v[pos(j)],Jac(i,j,x))
    return m
def take(n,x,w):
    m=np.zeros((len(f.x(n)),len(f.x(n))))
    for j in range(2,n+1):
        if not prim(j).size:continue
        m[pos(j),pos(j)]=np.eye(len(prim(j).T))*(Jac(j,j,x)@w)
        for i in range(2,j-1):
            if not prim(i).size:continue
            m[pos(i),pos(j)]=C(i,j)*(Jac(i,j,x)@w)
    return m
def adj2(a,b,x,w,v,F):
    # norm on adjoint
    c=beta(2*a,2*b+4)/(24*beta(a+1,b+1)**2)
    p=lambda x:x**a*(1-x)**b/beta(a+1,b+1)
    y=x[:,None]*x
    B=2*(p(x)*w*x)@((2-x[:,None]-y)*p(y))@(w*F)
    return c+B
def test(n,ix):
    v,s=goals(n)
    x,w=roots_legendre(110)
    x=(x+1)/2;w=w/2
    F=v@get(n,v,x)
    print('check A',v@get(n,s,np.array([.03,.04,.06,.08,.1,.2,.5,.615])))
    Q=lookup(n)
    invs=[]
    for z in [.7247800564,-.01542783951]:
        P=Q-z*np.eye(*Q.shape)
        aa,d,U=sla.svd(P,full_matrices=False)
        invs.append((aa[:,:-1],aa[:,:-1]@(U[:-1]/d[:-1,None])))
    for a,b in ix:
        W=x**a*(1-x)**b/beta(a+1,b+1)
        Y=take(n+7,x,w*W)
        u=np.pad(v,(0,len(Y)-len(v)))
        t=np.pad(s,(0,len(Y)-len(s)))
        r=Y.T@u
        g=Y@t
        N=adj2(a,b,x,w,v,F)
        R1,R2=np.linalg.norm(r),np.sqrt(N)
        costs=[]
        for (zz,z),f0 in zip(invs,[g,r]):
            d=z.T@f0
            costs.append((np.linalg.norm(f0-zz@(zz.T@f0)-(u if z.shape and f0 is g else t)*(u@f0 if f0 is g else t@f0)),np.linalg.norm(d)))
        print(a,b,'A,B',round(u@g,6),'norm',np.round([np.linalg.norm(g),R1,R2],5),'tail',np.round([np.linalg.norm(q[len(v):]) for q in [g,r]],6),'inv',np.round(costs,5).reshape(-1),'rem2',round(N-R1**2,7),flush=True)
if __name__=='__main__':
    test(int(sys.argv[1]),[(3,25),(4,30),(5,35),(6,40),(13,8),(17,10),(20,12),(24,14)])



