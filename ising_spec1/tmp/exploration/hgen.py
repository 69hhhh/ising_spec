from align15 import align
from sq15 import *
import json
def out(x):return {str(round(t*40)):format(v*np.exp(t*m),'.24g') for t,v in zip(*x) if abs(v)>1e-18}
x=opt(3.e-13,.05,exp=4.)
j=align([5.332],.25,1.e7,5.332,1,1,-1,[5.327,5.337],dt=.10)
if not j:j=align([5.332],.25,1.e7,5.332,1,1,-1,[5.327,5.337],dt=.05)
D=dict(f=g(2e-5,8.54,N=44),r=x,sq=sq(x,.2,dt=.1),major=major(x,.20,dt=.05),first=j)
print({k:(len(out(v)),sum(abs(v[1])*np.exp(m*v[0]))) for k,v in D.items()})
with open("response_filters.json","w") as fh:json.dump({k:out(v) for k,v in D.items()},fh,indent=2)
