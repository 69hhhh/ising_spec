"""Exact coordinates from the adjacent joint Gram construction."""
from pathlib import Path
import json, sys, time
import fusion_gram as f
def build(n):
    name=Path('data')/f'words{n}.json'
    name.parent.mkdir(exist_ok=True)
    st=time.monotonic()
    data=[]
    for w in f.wordsat(n-2):
        v,d=f.vec(w)
        data.append((w,v,d))
        print(len(data),w,round(time.monotonic()-st,1),flush=True)
    name.write_text(json.dumps(data), encoding='utf8')
if __name__=='__main__':
    build(int(sys.argv[1]) if len(sys.argv)>1 else 40)

