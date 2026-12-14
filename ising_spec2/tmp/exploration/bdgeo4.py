from bdgeo3 import *
import inspect
exec(inspect.getsource(g.find).replace('.99913','.99998').replace('return [dual,flows,rnd(-M.dual_value[1].ravel())]', 'return [float(p.value)]').replace('return [desc,children]', 'return [max(w[0] for w in children)]'),g.__dict__)
g.verify=lambda ctx,y:y[0]
if __name__=='__main__':
    for s in (2752,):
        for x,y in [(3504,2618),(2000,3504),(3504,3504),(3504,2998),(2998,3504),(2618,2752),(2752,2998),(2998,2618),(2000,2998),(2618,2618)]:
            for t0 in (2000,2618,2752,2998):
                try:test3([x,y,2000,2618,s,t0,2752],False,True)
                except Exception as e:print(e)
