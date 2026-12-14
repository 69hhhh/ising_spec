"""Cyclotomic arithmetic and directed inequalities for the eighth physical shell."""
from ward_pairs import P,mod,r,z,sub,scale,gcd,chi,inv,conj
from flint import arb as A,ctx
ctx.prec=192
g=A.pi()/30
B=2*(6*g).cos()
D=2*B*(7*g).cos()
G=2*B*g.cos()
M=2*D*g.cos()
k=D*g.sin()
K=B*(2*g).sin()
b,c,d,e,f,l=map(A,('2','2.618','2.752','2.86','3.40','3.50'))
def ck(a):
    if not a:raise ArithmeticError('eighth-mass check failed')
def rank(columns):
    u=[]
    for w in columns:
        for i,a in u:w=sub(w,scale(a,w[i] if i<len(w) else P([])))
        if any(w):
            i=next(i for i,t in enumerate(w) if t)
            u.append((i,scale(w,inv(w[i]))))
    return len(u)
def col(i,k0):
    return [(r(i,j)*z(k0*j))%mod for j in [1]+chi]
def check():
    for j in [1]+chi:
        ck(((z(j)+z(-j))*r(4,j)-r(8,j))%mod==0)
        ck((r(4,j)*z(j)+r(2,j)*z(28*j)-z(6*j))%mod==0)
        ck((r(4,j)*z(-j)+z(6*j)-r(6,j)*z(j))%mod==0)
        ck((r(2,j)*z(2*j)+r(6,j)*z(-j)-r(8,j))%mod==0)
        ck((r(6,j)*z(j)-r(2,j)*z(2*j)-r(2,j))%mod==0)
    print('DD, BD, AD, BG cyclotomic identities verified')
    for i in (6,8):
        h=r(i)
        n=[[P([3])],[h],[h*h%mod,-2*h]]
        for j in range(3,12):
            n.append(sub(scale(n[-1],h),[P([])]+sub(scale(n[-2],h),n[-3])))
        ck(gcd(sub(n[7],[r(i,7)]),sub(n[11],[r(i,11)]))==[P([1])])
        print('AAA gcd at',i,'is 1')
    V=[col(4,0),col(4,-2),col(2,27)]
    ranks=[rank(V),rank(V+[[conj(x) for x in a] for a in V]),
           rank([V[0],col(6,0)]),rank(V+[col(2,1)]),rank(V+[col(2,-1)])]
    ck(ranks==[3,4,2,4,4])
    print('ranks',ranks)
    ck(2*(66*g).cos()>0 and 4*(66*g).cos()*(44*g).cos()<0)
    ck(1+B<c+A('.0001') and c<1+B and e-A(1)+B<l)
    ck(f<1+D and G<f and f-B<2*g.cos() and f-1<D)
    ck(M>A('4.78') and G>A('3.218') and M<2*c)
    U=(B/2)**2+(k-K)**2
    ck(U>0 and U<1)
    print('M,G,u',M.str(16),G.str(16),U.str(14))
    for i,j,v,s in [(c,d,0,2*k),(d,c,0,2*k),(b,l,B,2*K),(c,f,B,2*K)]:
        n=((v+i-j)**2+s**2).sqrt()/(i+j-M)
        ck(n<A('.97'))
        print('slope',float(i),float(j),n.str(12))
    m0=A('4.72')
    h1=A('5.235')
    for m in (m0,M):
        q=A('1.001')*2*k/(2*c-m)
        if m is m0:ck(q<1 and m+2*k<2*c)
        for h in (l,h1):
            v=k+(m-h)*q/2
            gap=lambda i,j:(i-h/2)*(j-h/2)-v**2
            t=h**2/4+v**2
            ck(t<(1+B)**2 and gap(d,d)>0 and gap(c,e)>0)
            if h is h1 or m is m0:ck(gap(c,c)>0)
            print('m,h,K,t,margins',*[a.str(12) for a in [m,h,v,t,gap(d,d),gap(c,e),gap(c,c)]])
    # Triangle flows.
    norm=lambda x,y:(x*x+y*y).sqrt()
    a1,a2=A('1.15'),A('.4')
    j1,j2=A('.45'),A('-.15')
    t1,t2=B/2,k+K
    ck(norm(a1,a2)<c/2 and norm(t1-a1,t2-a2)<b-c/2)
    ck(norm(j1,j2)<(b+c-f)/2 and norm(t1+j1,t2+j2)<(b-c+f)/2)
    for a in (A('1.2'),M/2):
        ck(norm(a-a1,k-a2)<c/2 and norm(a-j1,-k-j2)<(-b+c+f)/2)
    gp=2*(7*g).sin()/g.sin()
    ck(12<gp and gp<13)
    print('both triangle flows checked, d(g^2)/dm',gp.str(14))

if __name__=='__main__':check()
