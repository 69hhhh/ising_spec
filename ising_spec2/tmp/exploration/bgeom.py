from geom11 import *
def setup(j=0,short=0,d=.375,other=False):
 x=cp.Variable((3,2)); q=cp.Parameter((3,2)); cost=cp.sum(cp.multiply(q,x))
 z=cp.Constant([0.,0.])
 f=[];N=cp.norm
 X=[*x,z]
 for i,l in it.combinations(range(4),2):f.append(N(X[i]-X[l])<=1)
 for i,l,m in it.combinations(range(4),3):f.append(N(X[i]-X[l])+N(X[i]-X[m])+N(X[l]-X[m])<=2)
 a,b,c=x
 if short:f+=[(a+b-c)[0]<=4/3]
 # fixed i for j=2 (c), allowing v=dist c, choose any axis.
 for i in range(3):
    # max projection onto vector u; if minimizer differs from i, use maximum to get rid of neg norm.
    for l in range(3):
        if l==j:continue
        g=x[l]
        # choose e along weighted (a+ δ i) but minimizer unknown.
        # allow p_i = α_i in direction branch, combine triangle
 # minimax: sup_e min_i ( (1-d) e.a +2d e.i )=dist(0, (1-d)a+2d hull). Include LP epigraph via directional grid.
 dirs=v(range(0,60,2))
 for j0 in range(3):
    y=x[j0]; y1=x[(j0+1)%3]; y2=x[(j0+2)%3]
    # if max score A=e.a+Rac then
    # A+δ min(Bi)= min(A+δ Bi)≥ min( (1-δ)A+2δ ti, (1-δ)A+2δ tb,...)
    # min t_i direction can be bounded using average t_min and diameter, but direct enumeration.
    # alternate select e based on fixed q, single branch for all j
 e=v([j[0]])[0];u=x[j[1]]
 for y in x:
    for g in x:
        if g is y:continue
        f+=[(1-d)*(e@g+N(g-y))+(1+d)*N(y)+2*d*(e@u)<=2]
        # improvement: if uses u and g=y, fixed
 f+=[e@u<=e@w for w in x]
 if other:
    for y in x:
        for g in x:
            f+=[N(g-y)+N(g)+N(y)<=2]
 gs=cp.Problem(cp.Maximize(cost),f)
 def solve(u):
    q.value=u
    gs.solve(solver="CLARABEL")
    if gs.value==None:return (0,x.value)
    return (gs.value,x.value.copy())
 return solve
if __name__=='__main__':
 for h in [0,1,2,3,4,5,6]:
    u=v([-h/2,h/2,12-h/2])
    ys=[]
    for g in [-h/2,0,h/2,4-h/6,6-h/2,7]:
       ys.append(max([setup((g,j),h==0)(u) for j in range(3)],key=lambda y:y[0]))
    a,b=min(ys,key=lambda y:y[0])
    print(h,[round(float(r[0]),4) for r in ys],b.round(3).tolist(),flush=True)

