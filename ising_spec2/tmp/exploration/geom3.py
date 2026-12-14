from fivedecay2 import *
def make(short,j,ang=0):
 x=cp.Variable((3,2)); q=cp.Parameter((3,2)); cost=cp.sum(cp.multiply(q,x))
 z=cp.Constant([0.,0.])
 f=[];N=cp.norm
 X=[*x,z]
 for i,l in it.combinations(range(4),2):f.append(N(X[i]-X[l])<=1)
 for i,l,m in it.combinations(range(4),3):f.append(N(X[i]-X[l])+N(X[i]-X[m])+N(X[l]-X[m])<=2)
 v0=v([ang])[0]
 for i in range(3):f.append(2*x[i]@v0+.61*x[j]@v0<=2)
 a,b,c=x
 h=[a+b-c,a+c-b,b+c-a]
 F=[N(a-b)+N(c),N(a-c)+N(b),N(b-c)+N(a)] # order: for S=a+b-c, noncross F(T,U)=|a-b|+|c| etc
 # if F0 largest and min replaces by F1 or F2 max; other components <= corresponding.
 # alternatively all 3 impose own bound except one
 gs=[]
 for t in range(3):
    ff=f+[N(h[i])+F[l]<=2 for i in range(3) for l in range(3) if (l==i and i!=t) or (i==t and l!=t)]
    if short:ff+=[(a+b-c)[0]<=F[0]] # not convex! upper bound by 2-norm of complementary center usable
    gs.append(cp.Problem(cp.Maximize(cost),ff))
 def solve(u):
    q.value=u
    r=[]
    for g in gs:
        g.solve(solver='CLARABEL')
        r.append((g.value,x.value.copy()))
    return max(r,key=lambda w:w[0])
 return solve
def test():
 ds=[make(False,j) for j in range(3)]
 for h in [-10,-9.99,-9.9,-9,-8,-7,-6,-5,-4,-3,-2,-1,0,1,2,5,8,9]:
    vals=[f(v([-10,h,10])) for f in ds]
    b,y=max(vals,key=lambda x:x[0])
    print(h,np.round([z[0] for z in vals],7),y.round(2).tolist(),flush=True)
if __name__=="__main__":test()
