from bgbl import *
def regroot(k,h):
    return (pow(root,h,prime)*y(k,1))%prime
def misses(n):
    q=cases(n)
    i=1 if n in ('4A','BBA') else (2 if n=='4B' else 'ABCD'.index(n[-1])+1)
    X={regroot(i,h):('known',h) for h in range(60)}
    for h in range(7,31,2):
        x=pow(root,h,prime)
        T=[f//(w-x) if not f%(w-x) else f for f in q]
        ys,bad,vert=fiber(T,x)
        y1=[(u,[(j,k) for j in range(1,9) for k in range(60) if regroot(j,k)==u]) for u in ys if u not in X and u!=0]
        if y1 or vert or bad:print(n,h,y1,vert,bad,flush=True)
    y0,bad,vert=fiber(q,0)
    print('zero',n,[u for u in y0 if u and u not in X],vert,bad)
    Q=[normp(p,0,1) for p in q]
    y0,bad,vert=fiber(Q,0)
    print('inf',n,[u for u in y0 if u and u not in X],vert,bad)
def runall():
    for i in ['AAA','AAB','AAC','AAD','BBA','ABC','4A','4B']:misses(i)
if __name__=='__main__':runall()
