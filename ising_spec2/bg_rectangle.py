"""Real geometry for the BG relative transform. All inequalities use Arb."""
from flint import arb,ctx
ctx.prec=160
def require(v):
    if not v:raise ArithmeticError('unverified bound')
a=arb
B=2*(a.pi()/5).cos()
G=2*B*(a.pi()/30).cos()
X=a('1.33')
g=a('3.9562')
i=a(2)
j=a('4.418')
hmax=a('4.99')
d=(i+g-j)/2
def norm(x,y):return (x*x+y*y).sqrt()
def outer():
    L=(g+B-j)/2
    T=B-L
    require(0<L<T)
    v=L*X.tanh()
    require(g*(j-B)-G**2-2*L*G/X.cosh()+2*j*(T-(T*T-v*v).sqrt())>a('.023'))
    # theta=pi: condition r(p) > a cosh x - L
    require((j*j+(G*X.sinh())**2).sqrt()-G*X.cosh()>T-L)
    require(B*a('.67').cosh()<2 and G*a('.66').cosh()<g)
    require(G*a('.66').sinh()-B*a('.67').sinh()<a('1.12'))
    require(G*a('.66')>B*a('.67')*a('.67').cosh())
    require(B*a('.67').sinh()<a('1.17') and norm(B,a('1.17'))<2)
    print("outer PASS")
def absolute():
    p=a('.388')
    require(B-p<i-d and p<d and p+a('2.79')<g-d)
    require(G<a('3.219'))
    for k in range(2790,3219):
        t=a(2*k+1,1)/2000
        r=(a('4.39')**2-B**2-t**2)/(2*B*t)
        require(0<r<1)
        for n in range(57):
            q=a(n)/100
            p=B-((i-d)**2-q*q).sqrt()+a('.0002')
            if not(norm(p,q)<d and norm(B-p,q)<i-d):continue
            if (t**2+p*p+q*q+2*t*(p*r-q*(1-r*r).sqrt())<(g-d)**2 and
                    norm(p-t,q)<g-d):break
        else: raise ArithmeticError(k)
    print("absolute PASS")
def emin(m):return (m*m+B*B-G*G)/(2*m)
def normal(m,e):
    return i+g-m-((2*e-m+g-i)**2+4*(B*B-e*e)).sqrt()
def check(m,e):
    if e>B or e<emin(m):return True
    if normal(m,e)>a('.02'):return True
    if not (a('1.30')<e<a('1.51')):return False
    K=(B*B-e*e).sqrt()
    def disc(b,c,h):
        return b+c-h-norm(2*e-m+(m-h)*a('.26')-b+c,2*K+(m-h)*a('1.65'))
    if not(disc(i,g,hmax)>a('.06') and disc(i,a('4.4'),j)>a('.03')
           and disc(a('2.61'),g,j)>a('.24')):return False
    s=a('.4')
    u=((i-d)**2-s*s).sqrt()-a('.001')
    v=((g-d)**2-s*s).sqrt()-a('.001')
    return (norm(u,s)<i-d and norm(v,s)<g-d and m>u+v and
            norm((2*e-m-u+v)/2,K-s)+a('.836')*(m-u-v)<d)
def visit(m0,m1,e0,e1,h=0):
    m=a(m0+m1,m1-m0)/2000000
    e=a(e0+e1,e1-e0)/2000000
    if check(m,e):return 1,h
    if h>=38:raise ArithmeticError((m,e))
    if m1-m0>e1-e0:
        t=(m1+m0)//2
        u,v=visit(m0,t,e0,e1,h+1),visit(t,m1,e0,e1,h+1)
    else:
        t=(e1+e0)//2
        u,v=visit(m0,m1,e0,t,h+1),visit(m0,m1,t,e1,h+1)
    return 1+u[0]+v[0],max(u[1],v[1])
def tilted():
    require(norm(a('.26'),a('1.65'))<a('1.672'))
    for t0 in ['4.385','4.39','4.64','4.65']:
        m=a(t0)
        print(m,normal(m,emin(m)))
    m=a('4.65')
    require(normal(m,emin(m))>a('.02') and normal(a('4.64'),emin(a('4.64')))<a('.02'))
    require(normal(a('4.385'),emin(a('4.385')))<0)
    require(2*(2-B)>a('.02') and 2*(g-G)>a('.02'))
    require(emin(a('4.385'))>a('1.30') and B<a('1.62'))
    print('tilted',*visit(4385000,4650000,1300000,1620000))
    e=a(281,21)/200
    m=a(9035,265)/2000
    h=a(9408,572)/2000
    E=e+(h-m)*a('.37')
    require(E>1 and h-E>2)
if __name__=="__main__":
    outer()
    absolute()
    tilted()
    print('PASS')
