from bgk import *
def cases(name):
    if name in ('4A','4B'):return P4(1 if name=='4A' else 2)
    if name=='ABC':return list(abc().values())
    return list(tri(1 if name[0]=='A' else 2,'ABCD'.index(name[2])+1).values())
def normp(p,ic=0,wc=0):
    return K.from_dict({(p1 if not ic else p.degrees()[0]-p1,0,k if not wc else p.degrees()[2]-k):t for (p1,_,k),t in p.to_dict().items()})
def rotate(q,y0,x0):
    return [p.compose(v+y0,t,w+x0) for p in q]
def blow(h,vert=False):
    m=min(a+c for a,b,c in h.monoms())
    return K.from_dict({(a if not vert else c,0,a+c-m):u for (a,b,c),u in h.to_dict().items()})
def fiber(q,x,deg=True):
    u=em(q,x)
    h=u[0].gcd(u[1]).gcd(u[2])
    defects=[(e.degrees()[0]-a.degree() if deg else min((i for (i,_,j),c in e.to_dict().items() if j==0),default=900)) for e,a in zip(q,u)]
    roots=[int(c) for c,n in h.roots()]
    bad=[(str(t),n) for t,n in h.factor()[1] if t.degree()>1]
    return roots,bad,min(defects)
def local(q,path,dep=0):
    g=[blow(f) for f in q]
    m=[min(a+c for a,b,c in h.monoms()) for h in q]
    if min(m)==0:return
    ys,bad,_=fiber(g,0,False)
    if bad:print('Tangent BAD',path,bad)
    if ys or any(all(a+c>n or a<n for a,b,c in h.monoms()) for h,n in zip(q,m)) and all(all(a+c>n or a<n for a,b,c in h.monoms()) for h,n in zip(q,m)):
        print(' '*(2*dep),path,m,'tan',ys,end=' ')
        gv=[blow(h,True) for h in q]
        vc=not any((0,0,0) in h.to_dict() for h in gv)
        print('vertical',vc,flush=True)
        if dep>28:raise RuntimeError()
        for y0 in ys:local(rotate(g,y0,0),path+[y0],dep+1)
        if vc:local(gv,path+['inf'],dep+1)
def rr(k,n):
    return red(prod(r(k),z(n)))
def profile(name):
    P=cases(name)
    print(name)
    for h in [7,9,11,13,15,17,19,21,23,25,27,29,0,-1,-2,-3,-4,-5,-6]:
        x=pow(root,h,prime) if h>0 else [0,626659,729526,60936,0,724694,713472][-h]
        q=[normp(p,0,h==-4) for p in P]
        U=w-x
        n=[]
        if any(not p%U for p in q):
            for i in range(len(q)):
                k=0
                while not q[i]%U:q[i]=q[i]//U;k+=1
                n.append(k)
        ys,bad,vert=fiber(q,x)
        if not (ys or bad or vert or n):continue
        print(h,'content',n,'n',len(ys),'other',bad,'inf',vert,flush=True)
        for y0 in ys:local(rotate(q,y0,x),[h,y0])
        if vert:local(rotate([normp(p,1) for p in q],0,x),[h,'inf'])
if __name__=='__main__':
    for name in ['AAA','AAB','AAC','AAD','BBA','ABC','4A','4B']:profile(name)

