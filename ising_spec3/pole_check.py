"""Arb bounds for division on the two physical sheets at large real rapidity."""
import windows as w
from flint import arb as a, arb_poly as P, ctx
from functools import cache
ctx.prec=420
z=P([0,1])
one=P([1])
rho=a(1)/170
def m(i,j=1):
    return w.val(w.r(i,j))
def determinant(rows):
    @cache
    def minor(cols):
        if not cols:return 1
        row=rows[-len(cols)]
        return sum(((-1)**i*row[k]*minor(cols[:i]+cols[i+1:])
                    for i,k in enumerate(cols) if row[k].degree()>=0),row[0]*0)
    return minor(tuple(range(len(rows))))
def res(f,g):
    s,t=len(f)-1,len(g)-1
    Z0=f[0]*0
    rows=[[Z0]*k+f+[Z0]*(t-1-k) for k in range(t)]
    rows+=[[Z0]*k+g+[Z0]*(s-1-k) for k in range(s)]
    return determinant(rows)
def aaa(i,b,jmax=11):
    R=m(i)
    # P_n in t=E2.  E1=R+z, E3=zt/(m+Rz), multiply P_n by (m+Rz)^n.
    W=m(b)+R*z
    U=W*(R+m(b)*z)
    rows=[[3*one],[U],[U**2,-2*W**2]]
    for j in range(3,jmax+1):
        f=[U*v for v in rows[-1]]
        f+=[P([])]*(j//2+1-len(f))
        for k,v in enumerate(rows[-2]):f[k+1]-=W**2*v
        for k,v in enumerate(rows[-3]):f[k+1]+=z*W**2*v
        rows.append(f)
    def eq(j):
        f=rows[j].copy()
        f[0]-=W**j*(m(i,j)+m(b,j)*z**j)
        return f
    u=res(eq(7),eq(jmax))
    t=u*P([(-1)**k*u[k] for k in range(u.degree()+1)])
    q=sum(abs(t[k]/t[0])*rho**k for k in range(2,t.degree()+1,2))
    assert q<1
    return 1,q.str(7)


from flint import acb as C, acb_poly as CP, acb_mat
from math import ceil,log2
@cache
def roots(N):
    return [(C(2*k)/N).exp_pi_i() for k in range(N)]
def transform(vals):
    N=len(vals)
    if N==1:return vals
    x,y=transform(vals[::2]),transform(vals[1::2])
    p=[v*t for v,t in zip(roots(N),y)]
    return [u+v for u,v in zip(x,p)]+[u-v for u,v in zip(x,p)]
def resultant(f,g):
    s,t=len(f)-1,len(g)-1
    rows=[[0]*k+f+[0]*(t-1-k) for k in range(t)]
    rows+=[[0]*k+g+[0]*(s-1-k) for k in range(s)]
    return acb_mat(rows).det()
def certify(fn,degree,order):
    N=2**ceil(log2(degree+1))
    vals=[fn(t*rho) for t in roots(N)]
    h=transform(vals)
    coeffs=[h[-k].real for k in range(N)]
    assert all(0 in t.imag for t in h)
    assert all(0 in coeffs[i] for i in range(order))
    assert all(0 in coeffs[i] for i in range(degree+1,N))
    u=P(coeffs[order:degree+1])
    for k in range(6):
        q=sum(abs(u[j]/u[0]) for j in range(1,u.degree()+1))
        if q<1:
            return k,q.str(7)
        u=u*(1/u[0])
        t=u*P([(-1)**j*u[j] for j in range(u.degree()+1)])
        u=P(t.coeffs()[::2])
    raise ArithmeticError(q)
def mixed(i,h,b=1,c=1):
    # Target b,i. Alternative c,c,h. r^th powers on the two c legs.
    R,A,B2,C2=m(i),m(b),m(h)**2,m(c)**2
    def F(z):
        X=CP([0,1])
        u=R+A*z-X
        d=(A+R*z)*X-B2*z
        y=C2*z*X*u
        p,q=CP([2]),u
        fs=[]
        for j in range(2,12):
            p,q=q,(d*u if j%2==0 else u)*q-y*p
            if j in (7,11):
                f=(m(c,j)/m(c)**j)*q+d**(j//2)*((m(h,j)/m(h)**j)*X**j-m(i,j)-m(b,j)*z**j)
                assert f.degree()<=j+j//2
                fs.append([f[k] for k in range(j+j//2+1)])
        return resultant(*fs)
    extra={(4,2,2,1):2,(4,2,3,1):2,(5,2,3,1):2,(5,2,4,1):2,(5,2,1,2):1}
    return certify(F,320,30+extra.get((i,b,h,c),0))


def four(i,b=1):
    R,A=m(i),m(b)
    def F(z):
        W=A+R*z
        t=(R+A*z)*W
        X=CP([0,1])
        rows=[[CP([4])],[CP([t])],[t**2-2*X],[t**3-3*t*X,CP([3])]]
        for j in range(4,14):
            row=[CP([]) for _ in range(j//3+1)]
            for l,v in enumerate([t,-X,1,-z]):
                for n,c in enumerate(rows[-l-1]):row[n+int(l>=2)]+=v*c
            rows.append(row)
        for j in (7,11,13):rows[j][0]-=W**j*(m(i,j)+m(b,j)*z**j)
        fs=[]
        for j,degree in [(11,9),(13,11)]:
            f=res(rows[7],rows[j])
            assert all(0 in f[l] for l in range(degree+1,f.degree()+1))
            fs.append([f[k] for k in range(degree+1)])
        return resultant(*fs)
    return certify(F,11*68+9*84-2*9*11,{(6,1):0,(4,2):2,(5,2):1}[(i,b)])



class J:
    """Real power series: constant, l1 tail and l1 Euler derivative at rho."""
    def __init__(self,c,t=0,d=0):
        self.c,self.t,self.d=a(c),a(t),a(d)
    def __add__(self,o):
        if not isinstance(o,J):o=J(o)
        return J(self.c+o.c,self.t+o.t,self.d+o.d)
    __radd__=__add__
    def __neg__(self):return J(-self.c,self.t,self.d)
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        if not isinstance(o,J):o=J(o)
        return J(self.c*o.c,abs(self.c)*o.t+self.t*o.n(),
                 self.d*o.n()+self.n()*o.d)
    __rmul__=__mul__
    def n(self):return abs(self.c)+self.t
    def inv(self):
        b=abs(self.c)
        assert b>self.t
        return J(1/self.c,self.t/b/(b-self.t),self.d/(b-self.t)**2)
    def __pow__(self,k):
        if k<0:return self.inv()**(-k)
        q=J(1)
        for _ in range(k):q=q*self
        return q
def es(i,j=7):return m(i,j)/m(i)**j
def div7(v,w):return sum(v**k*w**(6-k) for k in range(7))
def pair_bounds(i,b,l,k):
    M,A=m(i),m(b)

    def band(top):
        bot=a('2.418')
        assert top>bot
        return a((top+bot)/2,(top-bot)/2)
    L=m(l) if l else band(M+A-m(k))
    K=m(k) if k else band(M+A-m(l))
    s=J(0,rho,rho)
    T=J(1,'.1','.12')
    for _ in range(3):
        U=T*(L**2/A)
        W=A-U
        v=M+s*W
        nxt=(1+s*(M-v**-1*K**2)*(1/A))**-1
        if _==0:assert nxt.t<T.t and nxt.d<T.d
        T=nxt
    # Exactly one solution with the small leg u=z*U.  Swapping gives the other.
    assert (s*U).n()<a('.1') and v.t<a('.12')
    if l==b:
        if k==i:return None
        f=U*(A*v-s**2*U*M)**-1*(v**-7)*(
            div7(s*A,s*U)*es(b)-div7(v,J(M))*es(i))
        exp=2
    elif l:
        f=v**-7*(s**6*(m(b,7)-U**7*es(l))-W*div7(v,J(M))*es(i))
        exp=1
    else:
        assert k!=i
        # Multiplication by the positive scalar (L^2/A)^7 avoids interval cancellation.
        f=T**-7*(m(i,7)+s**7*m(b,7)-v**7*es(k))
        exp=-7
    assert abs(f.c)>0
    q=(abs(exp)*f.t+f.d)/abs(f.c)
    return exp,q
def all_pairs(i,b):
    M,A=m(i),m(b)
    out=[]
    for k in range(5):
        for l in range(5):
            if ((m(k) if k else a('2.418'))+(m(l) if l else a('2.418'))>A+M
                and sorted([k,l])!=[b,i]):continue
            assert k or l
            ans=pair_bounds(i,b,l,k)
            if ans:out.append((l,k,ans[0],ans[1]))
    return out
channels=[(2,1),(3,1),(4,1),(5,1),(6,1),(4,2),(5,2)]




def degree_four():
    from sympy import symbols, Poly, resultant, expand
    X,Y,l,a1,a2=symbols('X Y l a1 a2')
    ps=[4,1,1-2*X,1-3*X+3*Y]
    for j in range(4,14):ps.append(expand(ps[-1]-X*ps[-2]+Y*ps[-3]-l*Y*ps[-4]))
    for j,d in ((11,9),(13,11)):
        v=Poly(resultant(ps[7]-a1,ps[j]-a2,Y),X)
        assert v.degree()==d
    print('Symbolic four-leg degree identities PASS')
def orders_at_zero():
    import bootstrap as bt
    for h,k,u,v in [(4,2,5,-3),(4,3,9,-4),(5,3,2,-1),(5,4,8,-3),(5,2,4,-4)]:
        i=2 if h==5 and k==2 else 1
        assert bt.plus(bt.mass(i,u),bt.mass(k,v))==bt.mass(h)
        assert (v%30)!=0
    for h,angles in ((4,(3,5,-9)),(4,(9,-5,-3)),(5,(0,2,-2))):
        assert bt.reduce60(bt.Counter(angles))==bt.mass(h)
    assert sum((a(t)*a.pi()/30).sin() for t in (8,-6,-4))>0 or sum(
               (a(t)*a.pi()/30).sin() for t in (8,-6,-4))<0
    for j in (7,11):
        for i in range(1,7):
            for k in range(1,i):
                assert abs(es(i,j)-es(k,j))>0
    print('Additional common roots at z=0 PASS')
def extended_cone():
    import cone
    R=cone.R
    assert R(5)[0]==cone.I[7]
    assert R(2)[3]==R(3)[1]==R(5)[0]
    assert R(1)[3]==cone.I[3] and R(2)[1]==cone.I[5] and R(4)[0]==cone.I[6]
    assert cone.A[7]==(0,0,0,1,0,1,1,0)
    for k in range(30):
        assert sum(R(k)[0][j] for j in (3,5,6))-R(k+1)[0][7]==(R(k-1)[0][7] if k else 0)
        assert sum(R(k+1)[0][j] for j in (3,5,6))-R(k)[0][7]==R(k+2)[0][7]
    angles=[k for k in range(1,30) for _ in range(R(k)[0][7])]
    assert angles==[5,7,9,11,13,15,15,17,19,21,23,25]
    g=a.pi()/30
    q=2*(2*g).cos()*sum((k*g).sin() for k in angles)
    bound=a('19.05369')
    assert 2*(3*g).cos()>a('.06') and q>bound
    assert 100*bound>1905 and (100*bound).log()>a('7.55') and 100*bound**2>36304
    print('Extended column checks PASS, lower estimate',q.str(13))

def checks():
    assert a('5.15').exp()>170 and m(2)+m(5)-2<a('2.575')
    g=a.pi()/30
    assert 2*g.cos()>a('.06') and (7*g).sin()/g>a('2.30')
    from itertools import combinations_with_replacement
    for i,b in channels:
        cut=m(i)+m(b)
        known=set()
        for n in [3,4]:
            for out in combinations_with_replacement(range(1,6),n):
                diff=sum(m(l) if l!=5 else a('2.418') for l in out)-cut
                assert diff>0 or diff<0
                if diff<0:known.add(''.join(' ABCDY'[l] for l in out))
        expected={s for s,t in [('AAA',3),('AAB',2+m(2)),('AAC',2+m(3)),
                  ('AAD',2+m(4)),('ABB',1+2*m(2)),('AAAA',4),('AAY',2+a('2.418'))] if cut>t}
        assert known==expected
    for i,b in channels:
        print('Channel',b,i,flush=True)
        R=m(i)/m(b)
        q=m(i,7)/m(b,7)
        x=J(0,rho,rho)
        f=((R+x)*(1+x*R)**-1)**7*(1+q*x**7)-q
        assert f.t+rho**7<abs(f.c)*a('.16') and R*rho<1
        assert (rho**6+abs(q/R))*rho**2/(R*(1-rho**2))<3*abs(q)/R**2
        worst={}
        for l,k,r,d in all_pairs(i,b):
            assert d<{1:a('.31'),2:a('.06'),-7:a('2.30')}[r]
            worst[r]=max(worst.get(r,0.),float(d.upper()))
        print('Pair errors:',worst,flush=True)
        M=m(i)+m(b)
        assert M<2*a('2.418') and (M<1+2*m(2) or (i,b)==(5,2))
        assert M<1+m(2)+m(3) and M<3+m(2)
        assert M<2+a('2.418') or (i,b)==(5,2)
        if M>3:print('AAA',*aaa(i,b),flush=True)
        for h in (2,3,4):
            if M>2+m(h):
                print('AA'+' ABCD'[h],*mixed(i,h,b),flush=True)
        if M>1+2*m(2):print('ABB',*mixed(i,1,b,2),flush=True)
        if M>4:print('AAAA',*four(i,b),flush=True)
    print('Positive chirality pole checks PASS. See mixed_check.py for BF / AAY.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    extended_cone()
    degree_four()
    orders_at_zero()
    checks()

