from lowerg import *
from functools import lru_cache
import pickle
def quick(n,cap):
    wick.minor=lru_cache(maxsize=60000)(wick.minor)
    wick.sortedmerge=lru_cache(maxsize=300000)(wick.sortedmerge)
    def ok(w):
        return sum(w)<=38 or (w!=(29,29) and (sum(w)<=58 or w[0]<=cap) and ok(w[1:]))
    W=[w for w in f.wordsat(n-2) if ok(w)]
    log('words',len(W))
    path=Path("tmp/exploration/vec")
    path.mkdir(exist_ok=True)
    for i,w in enumerate(sorted(W,key=sum)):
        if w in mem:continue
        name=path/('_'.join(map(str,w))+'.dat')
        if name.exists():
            v,d=pickle.loads(name.read_bytes())
            mem[w]=v,Q(d)
        else:
            v,d=vec(w)
            name.write_bytes(pickle.dumps((v,str(d))))
    wick.sortedmerge.cache_clear()
    run(W,n,f'tmp/exploration/gram{n}.json')
if __name__=='__main__':quick(int(sys.argv[1]),int(sys.argv[2]))
