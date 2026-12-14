from bdgeo import *
import bdgeo as t
def base2(pk,mode):
    yield from old(pk,'full')
    if mode=="full":return
    q=mode[0];w=mode[1]
    yield sub(yz([1,1,-1,-1])[0],add(combo(q,dr[0]) if q else r[0],combo(w,dr[5]) if w else r[5]))
g.base=base2
def choices(i,j,un=False):
    gap=Q(i+j,1000)-m
    qt=(-delta-Q(i-j,1000))/gap
    qx=1/gap
    q=(Q(round(float(qt if not un else -qt)*100000),100000),Q(round(float(qx)*100000+1),100000))
    return [q,None] if un else [q,(1,0),(-1,0)]
def test2(gs,dis=False,all0=False):
    g.gaps=lambda _:gs
    g.search_data.cache_clear()
    best=0;errs=[]
    for q in choices(*gs[:2]):
        for w in choices(*gs[2:4],True):
            mode=(q,w)
            for pk in range(6):
                ctx=(0,pk,mode,0)
                try: best=max(best,float(g.verify(ctx,g.find(ctx))))
                except RuntimeError as e:
                    info=e.args[0]
                    if dis:print(pk,mode,info[1],info[3].round(4))
                    best=max(best,info[1]);errs.append((pk,mode))
                    if not all0:break
            if errs and not all0:break
        if errs and not all0:break
    print(gs,round(best,6),len(errs),flush=True)
if __name__=='__main__':
    b,c,d,e=2000,2618,2753,2999
    for q in [d,e]:
        for ij in [[c,c],[b,e],[c,e],[e,e]]:
            for t0 in [b,c,e]:
                test2(ij+[b,c,q,t0,t0],True)


