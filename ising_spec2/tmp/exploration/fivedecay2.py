import numpy as np,cvxpy as cp,itertools as it
def problem(n):
 x=cp.Variable((n,2)); q=cp.Parameter((n,2)); cost=cp.sum(cp.multiply(q,x))
 f=[x[0]==0];norm=cp.norm
 for i,j in it.combinations(range(n),2):
    f+=[norm(x[i]-x[j])<=1]
 for i,j,k in it.combinations(range(n),3):
    f+=[norm(x[i]-x[j])+norm(x[i]-x[k])+norm(x[j]-x[k])<=2]
 opt=[]
 for i,j,k,l in it.combinations(range(n),4):
    a,b,c=x[i]+x[j]-x[k]-x[l],x[i]+x[k]-x[j]-x[l],x[i]+x[l]-x[j]-x[k]
    vals=[norm(a),norm(b),norm(c)]
    bs=[norm(a-b)+norm(a+b),norm(a-c)+norm(a+c),norm(b-c)+norm(b+c)]
    Q=[(vals[i]+bs[j]/2)/2<=1 for i,j in [(2,0),(1,1),(0,2)]]
    for h in range(3):
        for t in range(3):
            if t!=2-h:opt.append([Q[h],(vals[2-h]+bs[t]/2)/2<=1])
 # use sum norms min by brute branch
 tasks=[]
 def build(f,rest):
    tasks.append((cp.Problem(cp.Maximize(cost),f),rest))
 build(f,opt)
 def run(qq):
    q.value=qq
    i=0;best=0;xx=None
    while i<len(tasks):
        p,G=tasks[i];i+=1
        p.solve(solver='CLARABEL')
        if p.value<=best:continue
        Z=next((m for m,gg in enumerate(G) if sum(g.violation()>1.e-6 for g in gg)>1),None)
        if Z is None:
            best=p.value;xx=x.value
        else:
            for sub in it.combinations(G[Z],1):build(p.constraints+list(sub),G[:Z]+G[Z+1:])
    del tasks[1:]
    return best,xx
 return run
def vv(h):return np.stack([np.cos(h*np.pi/30),np.sin(h*np.pi/30)],1)
def v(angles):return vv(np.array(angles))
if __name__=="__main__":
 r=problem(5)
 for theta in [5,2]:
    a,b=r(v([10,-10,30,theta,theta-30]))
    print(theta,a,b.round(3).tolist(),flush=True)


