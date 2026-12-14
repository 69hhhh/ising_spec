import numpy as np
from scipy.linalg import eigh
from itertools import product

def rows(w):
    def rep(s):
        return min(a[i:]+a[:i] for a in (s,s[::-1]) for i in range(w))
    r={}
    for s in product((0,1),repeat=w):
        r.setdefault(rep(s),[]).append(s)
    return list(r),list(r.values())

def model(w,b):
    s,g=rows(w)
    a=np.array(s)
    z=a.sum(1)
    k=(a!=np.roll(a,1,axis=1)).sum(1)
    n=np.array(list(map(len,g)))
    p=np.array(sum(g,[]))
    d=z[:,None]+p.sum(1)-2*a@p.T
    c=np.array([np.add.reduceat((d==j).astype(int),np.cumsum(n)-n,axis=1) for j in range(w+1)])
    return n,z,k,c

def scan(w,b):
    n,z,k,c=model(w,b)
    q=np.sqrt(2)-1
    D=q**k*(1-1/b)**z
    T=(q**np.arange(w+1)@c.reshape(w+1,-1)).reshape(len(n),-1)*D
    A=n*D
    e,v=eigh(np.sqrt(A[:,None]/A)*T)
    x=e[::-1]/e[-1]
    wt=(v[:,::-1].T@(z*v[:,-1]))**2
    K=(x[1:]**np.arange(12)[:,None])@wt[1:]
    for t in range(8):
        h=K[t:t+4][np.add.outer(range(2),range(2))]
        j=K[t+1:t+5][np.add.outer(range(2),range(2))]
        y=eigh(j,h,eigvals_only=True)[0]
        if y>x[1]**2:break
    print(w,b,len(n),x[1:3],np.log(x[2])/np.log(x[1]),t,y,np.sqrt(y))
if __name__=='__main__':
    for w in [8,10,12,14]:
        for b in [10,16,24,32]:scan(w,b)
