"""Joint estimate of the 1,2 transition using the adjacent Virasoro recursion."""
from response_cylinder import getHV,gram,need,norm,block_diag,np,eigh,arb,ctx,less

p=1.55
g=9*p**1.875
xi=1.18
tau=.145
weight=.061
alpha=np.array([.121,.119])
n=4076
def matrices():
    H,V=getHV(30,0,30,g)
    need(abs(arb(g)-9*arb("1.55")**(arb(15)/8))<arb('1e-14'))
    need(len(H)==n and norm(H-H.T)<1.e-8)
    e,U=eigh(H,driver='evd',check_finite=True)
    need(np.max(abs(e))<80 and min(e[1:]-e[:-1])>=0)
    need(norm(U.T@U-np.eye(n))<2.e-10 and norm(H-(U*e)@U.T)<2.e-8)
    need(np.max(abs(e[:3]-np.array([-26.453886,-18.161839,-13.020643])))<1e-6)
    need(e[3]>-9.964)
    less(V,1.85);less(-V,1.85)
    U[:,1:3]*=np.sign(U[:,0]@(V@U[:,1:3]))
    v=U.T@V@U
    print('Ritz data',e[:4],v[:3,:3],flush=True)
    del H,V
    B=[]
    for i,c in enumerate([13.54,18.68],1):
        S=g*g*block_diag(*[gram(30,0,b,30,c) for b in [0,1]])+.00055*np.eye(n)
        less(S,11.95)
        K=U.T@S@U
        K=(K+K.T)/2
        D=e-e[i];D[i]=1;X=1/D;X[i]=0
        P=np.sqrt(abs(X))
        less((K*P).T*P,[.2128,.3950][i-1])
        less((K*X).T*X,[.1056,.188][i-1]**2)
        print('S checks',i,K[i,i],flush=True)
        B.append(K)
        del S
    return e,(v+v.T)/2,B
def verify(e,V,S):
    need(V[0,1]>.12105 and V[0,2]>.04947 and V[1,2]>.13016)
    I=np.zeros((n,2));I[1,0]=I[2,1]=1.
    h=V[:,2:0:-1]-xi*I[:,::-1]
    need(max(np.linalg.norm(h,axis=0))<.35)
    def at(d):
        return (1-I)/(e[:,None]-e[None,1:3]+d+I)
    def lin(G):
        return G*h+I[:,::-1]/g-tau*I
    def twice(G,b):
        Y=G*b
        return G*(V@Y[:,::-1]-xi*Y[:,::-1])+(Y[:,::-1]+G*b[:,::-1])/g-2*tau*Y-2*weight*G*Y
    def apply(w):
        return np.column_stack([S[i]@w[:,i] for i in [0,1]])
    def candidate(d):
        G=at(d)
        w=-lin(G)/(2*alpha)
        for k in range(20):
            w=-(lin(G)+twice(G,apply(w)))/(2*alpha)
        return w
    corners=[candidate([x,y]) for x in [0.,.078] for y in [0.,.240]]
    mx=np.zeros(6)
    for i in range(13):
        for j in range(40):
            G=at([.003+.006*i,.003+.006*j])
            x=(i+.5)/13
            y=(j+.5)/40
            co=[(1-x)*(1-y),(1-x)*y,x*(1-y),x*y]
            w=sum(a*p for a,p in zip(co,corners))
            b=apply(w)
            base=np.sum(alpha*w*b)
            Z=twice(G,b)
            L=lin(G)
            grad=2*alpha*w+Z+L
            cost=base+np.sum(b*(Z/2+L))
            values=[-cost,np.linalg.norm(grad),max(np.linalg.norm(b,axis=0)),
                max(np.linalg.norm(G*b,axis=0)),max(np.linalg.norm(w,axis=0)),
                max(np.linalg.norm(L,axis=0))]
            mx=np.maximum(mx,values)
    print('grid maximum loss, gradient, b, Gb, w, linear',mx,flush=True)
    return mx
if __name__=='__main__':
    mx=verify(*matrices())
    need(np.all(mx<np.array([.00932,.000071,.494,.0247,.68,.162])))
    print('All grid comparisons passed.')




