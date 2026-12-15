import sys
sys.path.insert(0,'.')
from shortspin import *
from flint import nmod_mat
for t in ('AAAA','AAAB'):
 fs=[]
 for f in equations(t,'J'):
  a,b=map(min,zip(*f.monoms()))
  fs.append({(i-a,j-b):int(v)%P for (i,j),v in f.terms()})
 for n in range(6,24):
  if t=='AAAA':w=n;e=n;h=0
  else:w=n+9;e=n-1;h=5
  area={(i,j) for i in range(w+1) for j in range(e+1) if h<=i+j<=w}
  col={m:c for c,m in enumerate(sorted(area))}
  rs=[]
  for f in fs:
   for a in range(w+1):
    for b in range(e+1):
     if all((i+a,j+b) in area for i,j in f):
      r=[0]*len(col)
      for (i,j),v in f.items():r[col[i+a,j+b]]=v
      rs.append(r)
  rk=nmod_mat(rs,P).rank() if rs else 0
  print(t,w,e,h,len(col),len(rs),len(col)-rk)
  if rk==len(col):break

