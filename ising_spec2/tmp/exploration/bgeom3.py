from geom11 import *
def setup(branch,short=0,d=.375,extra=False):
 x=cp.Variable((3,2)); q=cp.Parameter((3,2)); cost=cp.sum(cp.multiply(q,x))
 z=cp.Constant([0.,0.])
 f=[];N=cp.norm
 X=[*x,z]
 r=cp.Variable((4,4),symmetric=True)
 for i,l in it.combinations(range(4),2):f+=[N(X[i]-X[l])<=r[i,l],r[i,l]<=1]
 for i in range(4):f+=[r[i,i]==0]
 for i,l,m in it.combinations(range(4),3):f.append(r[i,l]+r[i,m]+r[m,l]<=2)
 a,b,c=x
 if short:f+=[(a+b-c)[0]<=4/3]
 for phi,idx in branch:
    e=v([phi])[0]
    for y,i in enumerate(idx):
        if i<0:continue
        f+=[e@x[i]-r[i,y]<=e@x[j]-r[j,y] for j in range(3) if j!=i]
        for g in range(3):
            f+=[e@x[g]+r[g,y]+(1+d)*r[y,3]+d*(e@x[i]-r[i,y])<=2]
            f+=[(1-d)*(e@x[g]+r[g,y])+(1+d)*r[y,3]+2*d*(e@x[i])<=2]
 a,b,c=x
 gs=cp.Problem(cp.Maximize(cost),f)
 def solve(u):
    q.value=u
    gs.solve(solver="CLARABEL")
    return (gs.value,x.value.copy(),r.value.copy())
 return solve
if __name__=='__main__':
 for h in [0,2,4,6]:
    u=v([-h/2,h/2,12-h/2])
    ys=[]
    for g in [6-h/2]:
       ys.append(max([setup([(g,j),(0,(-1,-1,i)),(12-h/2,(l,-1,-1))],h==0)(u)+((j,i,l),) for i in (0,1) for l in (1,2) for j in it.product(*[list(set(range(3))-{k}) for k in range(3)])],key=lambda y:y[0]))
    a,b,r,j=min(ys,key=lambda y:y[0])
    print(h,[round(float(w[0]),4) for w in ys],j,b.round(3).tolist(),r.round(3).tolist(),flush=True)


