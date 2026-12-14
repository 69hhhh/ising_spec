from four_probe import *
from pathlib import Path
import json
d=json.loads(Path("data/seventh.json").read_text())
def arr(Z):
 return mp.matrix([[mp.mpf(str(e)) for e in row] for row in Z])
L=mp.cholesky(arr(G.tolist()))**-1
C=lambda m:np.array((L*m*L.T).tolist(),float)
U=C(arr(H.tolist())*mp.mpf(str(hmax)))
X=C(arr(d["shift"])/mp.mpf(".72478146"))
Y=C(arr(d["square"])/mp.mpf(".72478146")**2)
W=np.eye(len(X))
for s in [-.00108,.0120668,0.00061265,-.000257]:
 for k in [1e4,1e5,3e5,1e6,5e6,1e7,5e7,1e8,1e9,1e10]:
    K=Y-2*s*X+s*s*W
    e,V=np.linalg.eigh(U+k*K)
    v=V[:,0];print(s,k,round(e[0],6),round(v@U@v,6),round(v@X@v,8),'width',round(max(0.,(e[0]-9.11**2)/k)**.5,7))


