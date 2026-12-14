count=0;md=0;tick=time.time()
def rec(box,lv,need):
    global count,md
    count+=1;md=max(lv,md)
    params=[A(j).union(A(k))/den for j,k in zip(box[::2],box[1::2])]
    E,K,h=params; e=E+A('.825')*(h-d); f=h-e;k=K-A('.482')*(h-d)
    if (b-e)*(c-f)>k*k and b>e and c>f:return
    mask=test(e,f,k,need)
    if count%100000==0:print(count,md,[l.str(4) for l in params],round(time.time()-tick,2),flush=True)
    if not mask:return
    if lv>43:
        print('bad',*[l.str(14) for l in params],mask,e,f,k,flush=True);raise RuntimeError
    i=max(range(0,6,2),key=lambda i:box[i+1]-box[i])
    j=(box[i]+box[i+1])//2
    box1=box.copy();box1[i+1]=j;rec(box1,lv+1,mask)
    box2=box.copy();box2[i]=j;rec(box2,lv+1,mask)
den=1000*2**24
rec([x*2**24 for x in [440,515,680,870,2753,4000]],0,3)
print('PASS',count,md,time.time()-tick)

