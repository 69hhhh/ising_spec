"""Verify all pole bounds and descent steps by integer arithmetic."""
from collections import Counter
from mixed_check import check, check_seeds, vertices, particles, I, cost, order, sign

def key(i,j,d):
    return min(i,j),max(i,j),d

points = [(i,j,d) for i in particles for j in particles if i<=j for d in range(31)]

def extended(U,i,j,d):
    # Watson and cyclicity on the only extensions needed, -30 < d < 90.
    check(-30<d<90, "shift range")
    if d<0:
        return U[key(i,j,-d)]-order(i,j,-d)
    if d>60:
        return U[key(i,j,d-60)]-order(i,j,d-60)
    return U[key(i,j,min(d,60-d))]

def bounds(G,labels):
    U = {(i,j,d):min(cost(I[x],I[y],t) for x,y in [(i,j),(j,i)]
                      for t in [d,60-d]) for i,j,d in points}
    for i in particles:
        U[i,i,30]=1
    for a,b,c,u,v,h in G:
        if h==1:
            U[key(a,b,u+v)]=1
            U[key(a,b,30-u-v)]=0
    # Every update is an upper bound, no assumption on a fixed point.
    for step in range(8):
        old = U.copy()
        for i,j,d in points:
            for x,y in ((i,j),(j,i)):
                for a,b,c,u,v,h in G:
                    if c==x and h==1:
                        for w in (d,60-d):
                            U[i,j,d]=min(U[i,j,d], extended(old,a,y,w+u)+extended(old,b,y,w-v))
        if U==old:
            break
    for k in points:
        i,j,d=k
        n=order(i,j,d)
        check(n>=0, "no S zeros in strip")
        if 0<d<30:
            direct=k in labels
            if n%2:
                check(direct==(sign(i,j,d)==(-1)**(n//2)), ("leading sign",k))
            else:
                check(not direct, ("even",k))
            expected=n//2+int(direct)
        else:
            expected=int(i==j)*(1 if d==30 else -1)
        check(U[k]==expected, ("upper bound",k,U[k],expected))
    print("OK  all 1116 pair/angle bounds; synchronous passes including last:",step+1)
    return U

def choices(k,U,G,labels,oriented,kind):
    i,j,d=k
    for c0,n in ((i,j),(j,i)):
        for a,b,c,u,v,h0 in G:
            if h0!=1 or c!=c0:
                continue
            for l,m,e,r,s,p in G:
                if l!=a or m!=n or r+s!=d+u:
                    continue
                eta=d-v-s
                q=U[k]-p
                if not (0<=eta<30 and q>=0 and U[key(b,e,eta)]==q):
                    continue
                if extended(U,b,n,d-v)!=q:
                    continue
                if kind=="odd":
                    if q==0 or labels.get(key(b,e,eta))!=labels[k]:
                        continue
                elif order(b,e,eta)!=2*q:
                    continue
                # Check the outgoing angle, including both choices of the initial order.
                if kind=="odd":
                    out=oriented[c,n,d][1]
                    check(s+oriented[b,e,eta][1]==out, ("base rapidity",k))
                yield (p,q,c,n,a,b,e,u,v,r,s,eta)

def run():
    check_seeds(False)
    V=vertices()
    G=sorted({(a,b,c,u,v,(o+1)//2) for i,j,c,x,y,o in V
              for a,b,u,v in [(i,j,x,y),(j,i,y,x)]})
    labels={(i,j,x+y):c for i,j,c,x,y,o in V}
    oriented={(a,b,u+v):(u,v) for a,b,c,u,v,p in G}
    check(len(labels)==len(V) and len(oriented)==len(G), "unique angle")
    U=bounds(G,labels)
    counts=Counter()
    print("Columns: type, c j d, a b e, u v r s, eta, p q")
    for k in sorted(points,key=lambda k:(U[k],k)):
        i,j,d=k
        if not 0<d<30 or U[k]<1:
            continue
        if k in labels and U[k]==1:
            continue
        if k not in labels and order(i,j,d)%2:
            counts['crossed odd']+=1
            continue
        kind="odd" if k in labels else "even"
        paths=sorted(choices(k,U,G,labels,oriented,kind))
        check(paths,("no descent",k))
        p,q,c,n,a,b,e,u,v,r,s,eta=paths[0]
        counts[kind]+=1
        print(kind,c,n,d,a,b,e,u,v,r,s,eta,p,q)
    check(counts=={"odd":62,"even":207,"crossed odd":62}, "pole census")
    print("OK  all higher direct and even descents, crossed odd checked by bounds:", dict(counts))

if __name__=="__main__":
    run()
