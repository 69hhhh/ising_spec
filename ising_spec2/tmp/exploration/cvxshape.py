from shape4 import *
import cvxpy as cp
d=cp.Variable((3,2));s,t,u=[d[i] for i in range(3)]
N=cp.norm
F=lambda x,y:(N(x+y)+N(x-y))/2
H=[N(s)+F(s,t),N(s)+F(s,u),N(t)+F(s,u),N(u)+F(s,t)]
P=(s+t+u)/2
y=[P]+[x-P for x in (s,t,u)]
for j in itertools.combinations(range(4),3):H.append(sum(N(y[a]-y[b]) for a,b in itertools.combinations(j,2))/2)
for k in [kk(1,v,9,5,1,v,9,5),kk(1,1,1,1,1,v,9,5)]:
 for i in [4,8]:
    con=[x<=1 for x in H[:i]]
    p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(d,k))),con)
    p.solve(solver='CLARABEL')
    print(p.value,[round(float(w.dual_value),5) for w in con])
    print(d.value,flush=True)
