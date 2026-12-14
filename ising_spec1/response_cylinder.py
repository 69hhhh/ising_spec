"""Schur and Ritz checks on the 1.55 w cylinder for response.tex."""
from isolate_cylinder import getHV,gram,need,norm,block_diag,np,eigh,arb,ctx
from scipy.linalg import cholesky
ctx.prec=192
def a(t):return arb(str(t))
def less(M,h):
    n=len(M)
    Y=h*np.eye(n)-(M+M.T)*.5
    L=cholesky(Y,lower=True,check_finite=True)
    need(norm(Y-L@L.T)<1e-8 and np.sum(L*L)<20*n)
def check():
    p=a('1.55');g=9*p**(a(15)/8);g0=float(g)
    need(abs(arb(g0)-g)<a('1e-14'))
    H,V=getHV(30,0,30,g0)
    n=len(H)
    need(n==4076 and norm(H-H.T)<1.e-8)
    e,U=eigh(H,driver='evd',check_finite=True)
    need(np.max(abs(e))<80 and min(e[1:]-e[:-1])>=0)
    need(norm(U.T@U-np.eye(n))<2.e-10)
    need(norm(H-(U*e)@U.T)<2.e-8)
    need(np.max(abs(e[:3]-np.array([-26.453886,-18.161839,-13.020643])))<1e-6)
    need(e[3]>-9.964)
    less(V,1.85);less(-V,1.85)
    # Fix the signs of both low Ritz vectors, leaving the other columns unchanged.
    U[:,1:3]*=np.sign(U[:,0]@(V@U[:,1:3]))
    v=U.T@(V@U[:,:3]);v[:3]-=1.30*float(p)**.125*np.eye(3)
    print('Ritz data',e[:4],v[:3],flush=True)
    need(v[0,1]>.12105 and v[0,2]>.04947 and v[1,2]>.13016)
    table={(0,1):(.0291,.0110),(0,2):(.0326,.0140),(1,0):(.0109,.0148),
           (1,2):(.0720,.0083),(2,0):(.0262,.0156),(2,1):(.0612,.0486)}
    for i,c in enumerate([5.24,13.54,18.68]):
        S=g0**2*block_diag(*[gram(30,0,b,30,c) for b in [0,1]])+.00055*np.eye(n)
        less(S,11.9)
        R=U.T@S@U
        D=e-e[i];D[i]=1;X=1/D;X[i]=0
        Z=np.sqrt(abs(X))
        less((R*Z).T*Z,[.1104,.2128,.3950][i])
        less((R*X).T*X,[.059,.1056,.188][i]**2)
        print('i, Sii',i,R[i,i],flush=True)
        need(R[i,i]<[.0393,.0831,.1585][i])
        for j in range(3):
            if i==j:continue
            L=v[:,j]*X
            gn=np.linalg.norm(L);L[j]+=1/g0
            lin=np.sqrt(L@R@L);cross=L@R[:,i]
            print('i j norm, lin, cross',i,j,gn,lin,cross,flush=True)
            n0,b=table[i,j]
            need(gn<n0 and lin<b and np.linalg.norm(L)<.123)
            # Exact S differs from S by less than .001. L_i=0.
            if (i,j)==(1,2):need(cross>.00061)
            if (i,j)==(2,1):need(cross>.01003)

def budget():
    p=a('1.55')
    t=p**(a(1)/8)
    K=list(map(a,['.112','.215','.397']))
    N=list(map(a,['.060','.107','.190']))
    c=list(map(a,['5.24','13.54','18.68']))
    ss=list(map(a,['.0394','.0832','.1586']))
    ev=list(map(a,['-26.45388','-18.16183','-13.02063']))
    d=list(map(a,['.041','.076','.237']))
    T=[];Y=[];l=[];b=[];V=[];norms=[]
    for i in range(3):
        need(c[i]>ev[i]+a('31.683'))
        need(ev[i]+a('11.045')*p*p-a(1)/24+a('1e-10')-p*[a(0),a('5.327'),a('8.54')][i]<d[i])
        w=a('.93')*31-c[i]
        # Only the denominators below the target become smaller.
        fac=1 if i==0 else 1/(1-d[i]/a('5.14'))
        k=fac*K[i];m=fac*N[i]
        lam=1/(1-k);l.append(lam)
        alp=w/(a('1.07')*31+a('31.683')-ev[i]+a('.001')+d[i])
        b.append(alp/(1+alp*k))
        z=d[i]*lam
        T.append(z.sqrt())
        V.append(m*T[-1])
        eps=z*(m*m+1/w)
        norms.append((1+eps).sqrt())
        y=a('.09')+[a(0),a('5.34'),a('8.693')][i]/(9*p)
        Y.append((d[i]/(9*p*p)+eps*y).sqrt())
        print('i k m delta norm Y',i,*[v.upper().str(8) for v in [k,m,V[-1],norms[-1],Y[-1]]])
    table={(0,1):('.0293','.0112',0),(0,2):('.0328','.0142',0),(1,0):('.0111','.0150',0),
       (1,2):('.0722','.0085','.00038'),(2,0):('.0264','.0158',0),(2,1):('.0614','.0488','.00980')}
    def loss(i,j):
        gn,h,s=map(a,table[i,j])
        if j==0 or i==0:return h*T[i]
        return ((l[i]-b[i])*h*ss[i].sqrt()-(l[i]+b[i])*s)/2+d[i]*gn*V[i]
    for i,j,base in [(0,1,'.1210'),(0,2,'.0494'),(1,2,'.1301')]:
        # Vacuum signs also use the small G-shift.
        err=loss(i,j)+loss(j,i)+Y[i]*Y[j]*t
        if i==0:err+=sum(d[k]*a(table[k,h][0])*V[k] for k,h in [(i,j),(j,i)])
        val=(a(base)-err)/(norms[i]*norms[j]*t)
        print('i j loss lower',i,j,err.upper().str(9),val.lower().str(9),flush=True)
        need(err<[a('.011184'),a('.024825'),a('.029599')][i+j-1])
        need(val>[a('.1034'),a('.0226'),a('.0922')][i+j-1])
if __name__=='__main__':
    budget()
    check()
    print('All 1.55 w Ritz comparisons passed.')

