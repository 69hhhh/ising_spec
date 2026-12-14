from geom11 import *
import time
def problem(short,d=.375):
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
 features=v(np.linspace(-30,30,121))
 s=cp.Variable(3);F=cp.hstack([r[0,1]+r[2,3],r[0,2]+r[1,3],r[1,2]+r[0,3]])
 f+=[N(h)<=s[i] for i,h in enumerate([a+b-c,a+c-b,b+c-a])]
 def solve(u,thr=1.98):
    q.value=u
    best=thr; nodes=0; result=None
    def dfs(G,Ftest=True,dep=0):
        nonlocal nodes,best,result
        g=cp.Problem(cp.Maximize(cost),f+G)
        g.solve(solver="CLARABEL")
        nodes+=1
        if g.value<=best:return
        t=features@x.value.T
        R=r.value
        # k,y,g
        scores=(t[:,None,:]+R[None,:3,:3]).max(2)+(1+d)*R[None,3,:3]+d*(t[:,None,:]-R[None,:3,:3]).min(2)
        a,y=np.unravel_index(scores.argmax(),scores.shape)
        v1=scores[a,y]
        v2=0
        if Ftest:
            Q=s.value+F.value
            # use precise lengths
            aa,bb,cc=x.value
            Q=np.linalg.norm([aa+bb-cc,aa+cc-bb,bb+cc-aa],axis=1)
            ff=F.value
            v2=max(Q+np.minimum(ff,np.array([max(ff[1],ff[2]),max(ff[0],ff[2]),max(ff[0],ff[1])])))
        if max(v1,v2)<2.000001 or dep>18:
            result=(g.value,x.value.round(3).tolist(),r.value.round(3).tolist(),dep)
            best=g.value;return
        if v2>=v1:
            for i in range(3):
                dfs(G+[s[l]+F[k]<=2 for k in range(3) for l in range(3) if k!=i and (l==i or l==k)]+[F[k]<=F[i] for k in range(3) if k!=i],False,dep+1)
        else:
            e=features[a]
            l1,l2=[i for i in range(3) if i!=y]
            for i,k in [(l1,l2),(l2,l1)]:
                dfs(G+[e@x[i]-r[i,y]<=e@x[k]-r[k,y],x@e+r[y,:3]+(1+d)*r[y,3]+d*(e@x[i]-r[y,i])<=2],Ftest,dep+1)
    dfs([])
    return nodes,best,result
 return solve
if __name__=='__main__':
 for h in [6,3,1,.5,0,2,4,5]:
    u=v([-h/2,h/2,12-h/2])
    print(h,problem(h==0)(u,1.9995),flush=True)


