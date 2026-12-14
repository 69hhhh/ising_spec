from bdgeo2 import *
def rev(i,j,un):
    return [((-q[0],q[1]) if q else None) for q in choices(i,j,un)]
def test3(gs,un1=False,un2=False,dis=False):
    g.gaps=lambda _:gs
    g.search_data.cache_clear()
    best=0;errs=[]
    for q in choices(*gs[:2],un1) if not un1 else rev(*gs[:2],True):
        for w in choices(*gs[2:4],True) if un2 else rev(*gs[2:4],False):
            mode=(q,w)
            for pk in range(6):
                ctx=(0,pk,mode,0)
                try: best=max(best,float(g.verify(ctx,g.find(ctx))))
                except RuntimeError as e:
                    info=e.args[0]
                    if dis:print(pk,mode,info[1],info[3].round(4))
                    best=max(best,info[1]);errs.append((pk,mode))
                    break
            if errs:break
        if errs:break
    print(gs,round(best,6),len(errs),flush=True)
if __name__=='__main__':
    b,c,d,e,l=2000,2618,2752,2998,3504
    for x,y in [[c,c],[b,e],[d,c],[c,d],[b,l],[l,c],[c,e],[e,e]]:
        for p,q in [(b,b),(l,b),(l,l)]:
            test3([x,y,b,c,d,p,q],False,True)
    for x,y in [[c,c],[b,e],[d,c],[b,l],[c,e]]:
        for a0,b0 in [[c,c],[b,e],[d,c],[b,l],[c,e]]:
            if (a0,b0)<(x,y):continue
            test3([x,y,a0,b0,d,b,b])
